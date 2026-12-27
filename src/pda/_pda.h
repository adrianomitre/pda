#ifndef _MITRE_PDA_H_
#define _MITRE_PDA_H_

/* MACROS */

#define log_round(x) ( (x)/floor(x) <= ceil(x)/(x) ? floor(x) : ceil(x) )
#define min(a,b) ( (a) <= (b) ? (a) : (b) )
#define max(a,b) ( (a) >= (b) ? (a) : (b) )

/* The fact that C arrays' index start from 0 is often inconvenient in the context of
 * this library, making it necessary to subtract 1 from the iterator variable before
 * accessing the array position.
 * By using the slack variable it is possible to avoid this and possibly obtain some
 * performance gain, although wasting an irrelevant O(1) amount of memory.
 * Compiling with -DNSLACK disable this feature, prioritizing memory over speed. */
#ifndef NSLACK
	#define NUM_SLACK_POS 1
	#define idx(n) (n)
#else
	#define NUM_SLACK_POS 0
	#define idx(n) ((n)-1)
#endif

#define weight(n) weights[idx(n)] 
#define low_max_inharm(n) low_max_inharms[idx(n)] 
#define high_max_inharm(n) high_max_inharms[idx(n)] 
#define candidate(n) candidates[idx(n)] 
#define series(n) series[idx(n)] 
#define partial(n) partials[idx(n)] 

/* PDA-related data structure */

typedef struct partial_t {
	double frq;
	double mag;
} Partial;

/* spectral peak, used only by the noise-aware detection and the confidence */
typedef struct peak_t {
	unsigned short bin;
	double         frq;   /* interpolated frequency, in bins */
	double         level; /* interpolated power, in dB (arbitrary reference) */
	double         snr;   /* level above the local noise floor, in dB */
} Peak;

typedef enum {PARTIAL, REFERENCE} HarmonicType;

typedef struct harmonic_t {
	HarmonicType type;
	union part_ref_t {
		Partial*  partial;
		Partial** ref;
	} harm;
} Harmonic;

typedef struct candidate_t {
	double         prom; /* prominence (Eq. 8) */
	double         wahm; /* weighted average harmonic magnitude (Eq. 13) */
	unsigned short highest_possible_harm;
	Harmonic*      series;
} Candidate;

/* Complex-related data structure */

typedef struct complex_t {
    double re;
    double im;
} Complex;

/* general constants */
typedef enum {FALSE, TRUE} Boolean;
enum {OK, ERROR};
const static unsigned char MAX_ERR_MSG_LEN = 255;

/* trigonometric constants */
const static double TWO_PI = 6.283185307179586476925286766559;
const static double PI = 3.1415926535897932384626433832795;

enum {MIN_BIT_DEPTH = 8, MAX_BIT_DEPTH = 24};
enum {MIN_FFT_SIZE = 128, MAX_FFT_SIZE = 16384};
enum {MIN_SAMPLE_RATE = 128, MAX_SAMPLE_RATE = 192000};
const static unsigned char MAX_DYNAMIC_RANGE = 144;
const static unsigned short HARM_MYSTIC = 16;
const static double MAX_PEAK_FREQ_ADJUSTMENT = 0.5; /* 0.5 is the obvious choice, but 0.52 is also possible */
const static double THIRD_OCTAVE_UP_LOG10 = 0.10034333188799373173791296490816;
const static double QUARTER_TONE_UP   = 1.02930223664349;
const static double QUARTER_TONE_DOWN = 0.971531941153606;
const static double C8_FREQ = 4186.0090448096; /* freq. (Hz) of grand piano highest note */
const static double MIN_EXPECTED_F0_LOWER_BOUND = 20; /* minimum audible frequency */

/* noise floor constants */
#define NUM_NOISE_BANDS 28
#define MAX_NOISE_SAMPLES 100 /* per band */
const static double NOISE_FIRST_CENTER = 3;        /* center of the lowest band, in bins */
const static double NOISE_BAND_RATIO = 1.41;       /* each band spans at least half an octave */
const static double NOISE_MIN_HALF_WIDTH = 24;     /* and at least this many bins, to each side */
const static double NOISE_MIN_POWER = 1e-3;        /* avoids log(0) in digital silence */

/* confidence constants */
const static double CONF_MIN_SNR = 10;             /* weaker peaks do not count as harmonics, in dB */
const static double CONF_MAX_REL_DEVIATION = 0.03; /* from the exact harmonic, relative to it */
const static double CONF_MAX_DEVIATION = 0.25;     /* from the exact harmonic, relative to F0 */
const static short  CONF_HALF_WIDTH = 2;           /* half width of the Hann main lobe, in bins */

/* other constants */
#define NULL_PARTIAL_FREQ 0.123456789

/* Unit Testing functions */
extern void   pda_set_partials(const Partial p[], const unsigned short sz);

/* Debugging functions */
extern void     pda_print_spec(void);
extern double   pda_frame_energy(const int frame[]);
extern double   pda_spec_energy(void);
extern void     pda_print_inharms(void);
extern void     pda_print_weights(void);
extern void     pda_print_partials(void);
extern void     pda_print_candidates(void);
extern Partial* pda_get_strongest(void);

#endif /*_MITRE_PDA_H_*/
