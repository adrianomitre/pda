#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "pda_multi.h"

/* CONSTANTS */

#define NUM_LENS     5
#define NUM_SLOPES   13
#define FLOOR_LEN    4096                 /* frame of the noise floor estimate */
#define MAX_LEN      FLOOR_LEN
#define MAX_PARTIALS (MAX_LEN/4 + 1)      /* two local maxima are never adjacent */
#define MAX_HARM     700
#define MAX_SUBMULT  20
#define NUM_BANDS    7
#define NUM_KNOTS    (NUM_BANDS + 1)
#define NUM_TAPS     32                   /* interpolator used by the slopes */
#define NUM_PHASES   1024

static const double PI               = 3.1415926535897932384626433832795;
static const double TWO_PI           = 6.283185307179586476925286766559;
static const double LN_2             = 0.69314718055994530941723212145818;
static const double CENTS_PER_UNIT   = 1731.2340490667560888319096172023; /* 1200/ln(2) */
static const double THIRD_OCT_LOG10  = 0.10034333188799373173791296490816;
static const double MAX_F0           = 4186.0090448096; /* C8, as in pda.c */
static const double MIN_F0           = 20;
static const double MAX_PARTIAL_FRQ  = 6000;
static const double HEADROOM         = 120; /* magnitudes are in dB above full scale minus this */
static const double MIN_THRESHOLD    = 5;
static const unsigned short HARM_MYSTIC = 16; /* above it, tolerance is midway to the neighbors */

static const unsigned short LENS[NUM_LENS] = {768, 1024, 1536, 2048, 3072};
static const double SLOPES[NUM_SLOPES] =
	{-0.5, -0.4, -0.3, -0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5};
#define NO_SLOPE 6 /* position of 0 in SLOPES */
/* limits of the bands of the noise floor, in bins of FLOOR_LEN; the last one only sets a knot */
static const unsigned short BANDS[NUM_KNOTS + 1] = {2, 26, 50, 98, 194, 386, 770, 1536, 2048};

/* Values fitted on MDB-stem-synth, clean and with noise at 20 dB. One set for each mode, since
 * they were fitted separately. */
typedef struct {
	double margin;      /* threshold above the noise floor, in dB */
	double len_exp;     /* prominence is divided by the frame length to this power */
	double slope_cost;  /* and multiplied by exp(-slope_cost * |slope|) */
	double mean_exp;    /* candidates are ranked by prominence * mean magnitude ^ mean_exp */
	double closeness;   /* cents from the exact harmonic at which a partial counts exp(-1/2) */
	unsigned short num_starts; /* candidates are submultiples of this many strongest partials */
} Settings;

static const Settings PLAIN  = {5, 0.6, 0,   0.2,  30, 1};
static const Settings SLOPED = {3, 0.2, 0.8, 0.35, 20, 2};

/* TYPES */

typedef struct { double re, im; } Cplx;

typedef struct {
	unsigned short len;       /* of the real frame */
	double *hann;
	Cplx *twiddle;            /* exp(-2 pi i k/(len/2)), k < len/2 */
	Cplx *unpack;             /* exp(-2 pi i k/len),     k <= len/2 */
	double *offset[NUM_SLOPES]; /* instants read for each slope, in samples from the center */
} Plan;

typedef struct { double frq, mag; } Part;

/* STATE */

static Plan plans[NUM_LENS], floor_plan;
static const Settings *set;
static unsigned char use_slopes, prepared = 0;
static double fs, full_scale;            /* full_scale: 10 log10 of it, for a frame of 1 sample */
static double weight[MAX_HARM + 1], low[MAX_HARM + 1], high[MAX_HARM + 1], middle[MAX_HARM + 1];
static float *taps;
static double knot_frq[NUM_KNOTS];       /* natural log of the frequency, in Hertz */
static double x[MAX_LEN], pow_spec[MAX_LEN/2 + 1];
static Cplx packed[MAX_LEN/2], work[MAX_LEN/2], spec[MAX_LEN/2 + 1];
static Part parts[MAX_PARTIALS];

/* TABLES */

static void *xmalloc(const size_t size) {
	void *p = malloc(size);
	if (p == NULL) {
		fprintf(stderr, "pda_multi: out of memory.\n");
		exit(1);
	}
	return p;
}

/* the original harmonic weights, tolerance of a quarter tone and geometric rounding */
static void init_harmonics(void) {
	const double quarter_tone = pow(2, 1/24.0);
	unsigned short h;

	for (h = 1; h <= MAX_HARM; ++h) {
		const double n = h;
		weight[h] = h <= 4 ? 1
			: log10(sqrt((n+1)/n)*n / (sqrt(n/(n-1))*(n-1))) / THIRD_OCT_LOG10;
		low[h]  = h <= HARM_MYSTIC + 1 ? n/quarter_tone : n*sqrt((n-1)/n);
		high[h] = h <= HARM_MYSTIC     ? n*quarter_tone : n*sqrt((n+1)/n);
		middle[h] = sqrt(n*(n+1));
	}
}

static void init_plan(Plan *p, const unsigned short len) {
	const unsigned short half = len/2;
	unsigned short i, s;

	p->len = len;
	p->hann = (double*)xmalloc(len*sizeof(double));
	p->twiddle = (Cplx*)xmalloc(half*sizeof(Cplx));
	p->unpack = (Cplx*)xmalloc((half+1)*sizeof(Cplx));
	for (i = 0; i < len; ++i) {
		p->hann[i] = 0.5 + 0.5*cos(PI*(2.0*i-len)/len);
	}
	for (i = 0; i < half; ++i) {
		p->twiddle[i].re = cos(TWO_PI*i/half);
		p->twiddle[i].im = -sin(TWO_PI*i/half);
	}
	for (i = 0; i <= half; ++i) {
		p->unpack[i].re = cos(TWO_PI*i/len);
		p->unpack[i].im = -sin(TWO_PI*i/len);
	}
	/* pitch f0*exp(a*t), t in half frames, is constant in the time u = (exp(a*t)-1)/a */
	for (s = 0; s < NUM_SLOPES; ++s) {
		p->offset[s] = NULL;
		if (use_slopes && len != FLOOR_LEN && s != NO_SLOPE) {
			p->offset[s] = (double*)xmalloc(len*sizeof(double));
			for (i = 0; i < len; ++i) {
				p->offset[s][i] = half*log(1 + SLOPES[s]*((double)i-half)/half)/SLOPES[s];
			}
		}
	}
}

static void free_plan(Plan *p) {
	unsigned short s;
	free(p->hann);
	free(p->twiddle);
	free(p->unpack);
	for (s = 0; s < NUM_SLOPES; ++s) {
		free(p->offset[s]);
	}
}

static double bessel_i0(const double v) {
	double sum = 1, term = 1;
	int k;
	for (k = 1; k < 60; ++k) {
		term *= (v/(2*k))*(v/(2*k));
		sum += term;
	}
	return sum;
}

/* sinc under a Kaiser window (beta 9), at NUM_PHASES+1 fractions of a sample */
static void init_taps(void) {
	unsigned short p, k;
	taps = (float*)xmalloc((NUM_PHASES+1)*NUM_TAPS*sizeof(float));
	for (p = 0; p <= NUM_PHASES; ++p) {
		for (k = 0; k < NUM_TAPS; ++k) {
			const double d = (double)k - NUM_TAPS/2 + 1 - (double)p/NUM_PHASES, r = d/(NUM_TAPS/2);
			const double sinc = d == 0 ? 1 : sin(PI*d)/(PI*d);
			taps[p*NUM_TAPS + k] = (float)(sinc*bessel_i0(9*sqrt(r*r < 1 ? 1-r*r : 0))/bessel_i0(9));
		}
	}
}

/* SPECTRUM */

/* recursive DFT for n = 2^k or 3*2^k; tw holds the n0-point twiddles and n0 = n*step */
static void dft(const Cplx *in, const unsigned short stride, Cplx *out, const unsigned short n,
                const Cplx *tw, const unsigned short step) {
	unsigned short k;

	if (n == 1) {
		out[0] = in[0];
	} else if (n % 3 == 0) {
		const unsigned short m = n/3;
		const double c = -0.5, s = -0.86602540378443864676372317075294;
		dft(in, 3*stride, out, m, tw, 3*step);
		dft(in + stride, 3*stride, out + m, m, tw, 3*step);
		dft(in + 2*stride, 3*stride, out + 2*m, m, tw, 3*step);
		for (k = 0; k < m; ++k) {
			const Cplx a = out[k], b = out[k+m], d = out[k+2*m], u = tw[k*step], v = tw[2*k*step];
			Cplx p, q, t;
			p.re = b.re*u.re - b.im*u.im;  p.im = b.re*u.im + b.im*u.re;
			q.re = d.re*v.re - d.im*v.im;  q.im = d.re*v.im + d.im*v.re;
			out[k].re = a.re + p.re + q.re;
			out[k].im = a.im + p.im + q.im;
			t.re = a.re + c*(p.re + q.re);
			t.im = a.im + c*(p.im + q.im);
			out[k+m].re   = t.re - s*(p.im - q.im);
			out[k+m].im   = t.im + s*(p.re - q.re);
			out[k+2*m].re = t.re + s*(p.im - q.im);
			out[k+2*m].im = t.im - s*(p.re - q.re);
		}
	} else {
		const unsigned short m = n/2;
		dft(in, 2*stride, out, m, tw, 2*step);
		dft(in + stride, 2*stride, out + m, m, tw, 2*step);
		for (k = 0; k < m; ++k) {
			const Cplx a = out[k], b = out[k+m], u = tw[k*step];
			Cplx p;
			p.re = b.re*u.re - b.im*u.im;  p.im = b.re*u.im + b.im*u.re;
			out[k].re   = a.re + p.re;  out[k].im   = a.im + p.im;
			out[k+m].re = a.re - p.re;  out[k+m].im = a.im - p.im;
		}
	}
}

/* power spectrum of x[0..len-1], already windowed */
static void compute_pow_spec(const Plan *p) {
	const unsigned short half = p->len/2;
	unsigned short k;

	for (k = 0; k < half; ++k) {
		packed[k].re = x[2*k];
		packed[k].im = x[2*k+1];
	}
	dft(packed, 1, work, half, p->twiddle, 1);
	for (k = 0; k <= half; ++k) {
		const Cplx a = work[k % half], b = work[(half-k) % half], u = p->unpack[k];
		const double er = 0.5*(a.re + b.re), ei = 0.5*(a.im - b.im);
		const double or_ = 0.5*(a.im + b.im), oi = -0.5*(a.re - b.re);
		spec[k].re = er + or_*u.re - oi*u.im;
		spec[k].im = ei + or_*u.im + oi*u.re;
		pow_spec[k] = spec[k].re*spec[k].re + spec[k].im*spec[k].im;
	}
	/* the first and last bins as pda.c has them, so that the same peaks are found */
	pow_spec[0] = 0.25*(spec[0].re - spec[half].re)*(spec[0].re - spec[half].re);
	pow_spec[half] /= 4;
}

/* the frame as it is, windowed; center points to the instant of interest */
static void read_frame(const Plan *p, const int *center) {
	const int *first = center - p->len/2;
	unsigned short i;
	for (i = 0; i < p->len; ++i) {
		x[i] = first[i]*p->hann[i];
	}
}

/* the frame read along a slope, windowed */
static void read_warped_frame(const Plan *p, const int *center, const unsigned short s) {
	unsigned short i, k;
	for (i = 0; i < p->len; ++i) {
		const double at = p->offset[s][i], whole = floor(at), phase = (at - whole)*NUM_PHASES;
		const unsigned short q = (unsigned short)phase;
		const float part = (float)(phase - q);
		const float *t0 = taps + q*NUM_TAPS, *t1 = t0 + NUM_TAPS;
		const int *from = center + (int)whole - NUM_TAPS/2 + 1;
		float sum = 0;
		for (k = 0; k < NUM_TAPS; ++k) {
			sum += from[k]*(t0[k] + part*(t1[k] - t0[k]));
		}
		x[i] = sum*p->hann[i];
	}
}

/* NOISE FLOOR */

static int compare(const void *a, const void *b) {
	const double u = *(const double*)a, v = *(const double*)b;
	return (u > v) - (u < v);
}

static double median(double v[], const unsigned short n) {
	qsort(v, n, sizeof(double), compare);
	return n % 2 ? v[n/2] : 0.5*(v[n/2-1] + v[n/2]);
}

/* The lowest quarter of each band estimates the noise. A line in log frequency goes through the
 * bands, with half of their median slope. Writes the threshold at each knot, before the margin and
 * the frame length are accounted for. */
static void estimate_floor(const int *center, double line[]) {
	double sorted[MAX_LEN/2], level[NUM_BANDS], oct[NUM_KNOTS], v[NUM_BANDS*(NUM_BANDS-1)/2];
	const double ref = full_scale + 20*log10((double)FLOOR_LEN);
	double slope, base;
	unsigned short b, c, n;

	read_frame(&floor_plan, center);
	compute_pow_spec(&floor_plan);
	for (b = 0; b < NUM_BANDS; ++b) {
		const unsigned short size = BANDS[b+1] - BANDS[b];
		const double pos = 0.25*(size - 1);
		const unsigned short i = (unsigned short)pos;
		double low_quarter;
		memcpy(sorted, pow_spec + BANDS[b], size*sizeof(double));
		qsort(sorted, size, sizeof(double), compare);
		low_quarter = sorted[i] + (pos - i)*(sorted[i+1] - sorted[i]);
		/* noise power is exponentially distributed: from its lowest quarter to its mean */
		level[b] = 10*log10(low_quarter/-log(0.75) + 1e-9) - ref + HEADROOM;
	}
	for (b = 0; b < NUM_KNOTS; ++b) {
		oct[b] = knot_frq[b]/LN_2;
	}
	for (n = b = 0; b < NUM_BANDS; ++b) {
		for (c = b+1; c < NUM_BANDS; ++c) {
			v[n++] = (level[c] - level[b])/(oct[c] - oct[b]);
		}
	}
	slope = median(v, n);
	slope = 0.5*(slope < -8 ? -8 : slope > 2 ? 2 : slope);
	for (b = 0; b < NUM_BANDS; ++b) {
		v[b] = level[b] - slope*oct[b];
	}
	base = median(v, NUM_BANDS);
	for (b = 0; b < NUM_KNOTS; ++b) {
		line[b] = base + slope*oct[b];
	}
}

/* linear in log frequency between the knots, constant outside them */
static double threshold_at(const double frq, const double knots[]) {
	const double l = log(frq);
	unsigned short b = 0;
	while (b < NUM_KNOTS && knot_frq[b] < l) {
		++b;
	}
	if (b == 0) return knots[0];
	if (b == NUM_KNOTS) return knots[NUM_KNOTS-1];
	return knots[b-1] + (knots[b] - knots[b-1])*(l - knot_frq[b-1])/(knot_frq[b] - knot_frq[b-1]);
}

/* PARTIALS */

/* Local maxima, with the interpolation of Grandke as in pda.c. Magnitudes are in dB above the
 * threshold. Returns how many. */
static unsigned short extract_partials(const Plan *p, const double line[]) {
	const double ref = full_scale + 20*log10((double)p->len), bin = fs/p->len;
	const double gain = 10*log10((double)FLOOR_LEN/p->len);
	double knots[NUM_KNOTS];
	unsigned short i, n = 0;

	for (i = 0; i < NUM_KNOTS; ++i) {
		knots[i] = line[i] + gain;
		if (knots[i] < MIN_THRESHOLD) {
			knots[i] = MIN_THRESHOLD;
		}
		knots[i] += set->margin;
	}
	for (i = 1; i < p->len/2; ++i) {
		const double l = pow_spec[i-1], c = pow_spec[i], r = pow_spec[i+1];
		if (c >= l && c > r) {
			double a, d, g, frq, mag;
			if (l > r) {
				a = sqrt(c/l);
				d = (2*a - 1)/(a + 1) - 1;
			} else {
				a = sqrt(r/c);
				d = (2*a - 1)/(a + 1);
			}
			if (d >= -0.5 && d < 0.5) {
				frq = (i + d)*bin;
				if (frq >= MAX_PARTIAL_FRQ) {
					break;
				}
				g = d == 0 ? 0.5 : sin(PI*d)/(TWO_PI*d*(1 - d*d));
				mag = 10*log10(c/(g*g)) - ref + HEADROOM;
				if (mag > 0) {
					mag -= threshold_at(frq, knots);
					if (mag > 0) {
						parts[n].frq = frq;
						parts[n].mag = mag;
						++n;
					}
				}
			}
			++i; /* two local maxima are never adjacent */
		}
	}
	return n;
}

/* CANDIDATES */

/* prominence, mean magnitude and refined frequency of one candidate */
static double evaluate(const unsigned short n, const double cand, double *mean, double *refined) {
	double prom = 0, tot_weight = 0, frq_sum = 0, best = 0, best_frq = 0;
	unsigned short j, k, h, last = 0;

	/* partials are in rising order, so the harmonics never go back */
	for (j = 0; j <= n; ++j) {
		double mag = 0;
		h = 0;
		if (j < n) {
			const double ratio = parts[j].frq/cand;
			h = (unsigned short)ratio;
			if (h >= MAX_HARM) {
				h = 0;
			} else {
				double away;
				if (h < 1 || ratio > middle[h]) {
					++h;
				}
				if (ratio <= low[h] || ratio >= high[h]) {
					continue;
				}
				away = CENTS_PER_UNIT*(ratio/h - 1)/set->closeness;
				mag = parts[j].mag*exp(-0.5*away*away);
			}
		}
		if (h != last) {
			if (last > 0) {
				/* gaps count only up to the last harmonic found, as in pda.c */
				prom += best*weight[last];
				frq_sum += best_frq/last*best*weight[last];
				tot_weight += weight[last];
			}
			if (h == 0) {
				break;
			}
			for (k = last+1; k < h; ++k) {
				tot_weight += weight[k];
			}
			last = h;
			best = mag;
			best_frq = parts[j].frq;
		} else if (mag > best) {
			best = mag;
			best_frq = parts[j].frq;
		}
	}
	if (prom <= 0) {
		return 0;
	}
	*mean = prom/tot_weight;
	*refined = frq_sum/prom;
	return prom;
}

/* the best candidate of the current partials; returns its score, 0 if there is none */
static double best_candidate(const Plan *p, const unsigned short n, double *f0) {
	const double res = 2*fs/p->len, min_f0 = res > MIN_F0 ? res : MIN_F0;
	double best = 0, limit = 0;
	unsigned short s, j, i, first, last;

	for (s = 0; s < set->num_starts; ++s) {
		int start = -1;
		for (j = 0; j < n; ++j) { /* the next strongest partial */
			if ((s == 0 || parts[j].mag < limit) && (start < 0 || parts[j].mag > parts[start].mag)) {
				start = j;
			}
		}
		if (start < 0) {
			break;
		}
		limit = parts[start].mag;
		first = (unsigned short)ceil(parts[start].frq/MAX_F0);
		last = (unsigned short)floor(parts[start].frq/min_f0);
		if (first < 1) first = 1;
		if (last > MAX_SUBMULT) last = MAX_SUBMULT;
		for (i = first; i <= last; ++i) {
			double mean, refined, score = evaluate(n, parts[start].frq/i, &mean, &refined);
			if (score > 0) {
				score *= pow(mean, set->mean_exp);
				if (score > best) {
					best = score;
					*f0 = refined;
				}
			}
		}
	}
	return best;
}

/* INTERFACE */

void set_default_multi_values(PDA_Multi_Parameters *p) {
	p->sample_rate = 44100;
	p->bit_depth   = 16;
	p->use_slopes  = 0;
}

unsigned char prepare_pda_multi(const PDA_Multi_Parameters *args) {
	unsigned short i;

	assert(args != NULL);
	if (prepared) {
		fprintf(stderr, "prepare_pda_multi: cannot initialize multiple times consecutively.\n");
		return 1;
	}
	if (args->sample_rate != 44100) {
		fprintf(stderr, "prepare_pda_multi: sample_rate must be 44100.\n");
		return 1;
	}
	if (args->bit_depth != 8 && args->bit_depth != 16 && args->bit_depth != 24) {
		fprintf(stderr, "prepare_pda_multi: bit_depth must be 8, 16 or 24.\n");
		return 1;
	}
	fs = args->sample_rate;
	full_scale = 10*log10(4.0)*((double)args->bit_depth - 2);
	use_slopes = args->use_slopes != 0;
	set = use_slopes ? &SLOPED : &PLAIN;
	init_harmonics();
	for (i = 0; i < NUM_LENS; ++i) {
		init_plan(&plans[i], LENS[i]);
	}
	init_plan(&floor_plan, FLOOR_LEN);
	if (use_slopes) {
		init_taps();
	}
	for (i = 0; i < NUM_KNOTS; ++i) {
		knot_frq[i] = log(sqrt((double)BANDS[i]*BANDS[i+1])*fs/FLOOR_LEN);
	}
	prepared = 1;
	return 0;
}

double pda_multi_result(const int frame[], PDA_Multi_Result *result) {
	const int *center = frame + PDA_MULTI_FRAME_LEN/2;
	double line[NUM_KNOTS];
	PDA_Multi_Result r;
	unsigned short i, s;

	assert(prepared);
	assert(frame != NULL);
	r.f0 = r.score = r.slope = 0;
	r.frame_len = 0;
	estimate_floor(center, line);
	for (i = 0; i < NUM_LENS; ++i) {
		for (s = 0; s < NUM_SLOPES; ++s) {
			double score, f0 = 0;
			if (s == NO_SLOPE) {
				read_frame(&plans[i], center);
			} else if (use_slopes) {
				read_warped_frame(&plans[i], center, s);
			} else {
				continue;
			}
			compute_pow_spec(&plans[i]);
			score = best_candidate(&plans[i], extract_partials(&plans[i], line), &f0);
			score *= pow(LENS[i], -set->len_exp)*exp(-set->slope_cost*fabs(SLOPES[s]));
			if (score > r.score) {
				r.f0 = f0;
				r.score = score;
				r.frame_len = LENS[i];
				r.slope = SLOPES[s];
			}
		}
	}
	if (result != NULL) {
		*result = r;
	}
	return r.f0;
}

double pda_multi(const int frame[]) {
	return pda_multi_result(frame, NULL);
}

void finalize_pda_multi(void) {
	unsigned short i;
	if (prepared) {
		for (i = 0; i < NUM_LENS; ++i) {
			free_plan(&plans[i]);
		}
		free_plan(&floor_plan);
		if (use_slopes) {
			free(taps);
		}
		prepared = 0;
	}
}
