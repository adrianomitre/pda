#ifndef MITRE_PDA_H_
#define MITRE_PDA_H_

typedef struct pda_parameters_t PDA_Parameters;

struct pda_parameters_t {
	unsigned short frame_len;
	unsigned int   sample_rate;
	unsigned int   bit_depth;
	unsigned short max_submult;     /* maximum submultiple (i.e., maximum n in Eq. 3) */
	double         dynamic_range;   /* magnitude of full amplitude partial, in dB */
	double         min_expected_f0; /* minimum expected F0, in Hertz */
	double         max_expected_f0; /* maximum expected F0, in Hertz */
	double         min_rel_prom;    /* minimum relative prominence (Beta in Eq. 12) */

	/* Noise-aware partial detection. This is NOT part of the paper, and is off by default.
	 * When noise_aware is nonzero, dynamic_range is ignored. Instead, a spectral peak is a
	 * partial if it is less than max_level_drop below the strongest peak and either
	 *   - at least min_snr above the local noise floor, or
	 *   - at most snr_exempt_drop below the strongest peak.
	 * Magnitudes are then measured from max_level_drop below the strongest peak. */
	unsigned char  noise_aware;
	double         max_level_drop;  /* in dB */
	double         min_snr;         /* in dB */
	double         snr_exempt_drop; /* in dB */
};

/* F0 candidate of a frame, see pda_candidates() */
typedef struct pda_candidate_t {
	double f0;         /* in Hertz, refined in the same way as the one returned by pda() */
	double prom;       /* prominence (Eq. 8) */
	double wahm;       /* weighted average harmonic magnitude (Eq. 13) */
	double confidence; /* as in pda_confidence(), for this F0 */
} PDA_Candidate;

/* default values for PDA_Parameters fields */
const static unsigned short DEFAULT_FRAME_LEN       = 1024;
const static unsigned short DEFAULT_SAMPLE_RATE     = 44100;
const static unsigned short DEFAULT_BIT_DEPTH       = 16;
const static unsigned short DEFAULT_MAX_SUBMULTIPLE = 20;
const static double         DEFAULT_DYNAMIC_RANGE   = 50;
const static double         DEFAULT_MIN_REL_PROM    = 0.97;
const static unsigned char  DEFAULT_NOISE_AWARE     = 0;
const static double         DEFAULT_MAX_LEVEL_DROP  = 35;
const static double         DEFAULT_MIN_SNR         = 15;
const static double         DEFAULT_SNR_EXEMPT_DROP = 10;
/* The default values for MIN/MAX_EXPECTED_F0 are determined in runtime,
 * according to the sample_rate and frame_len */

/* PDA functions */
extern void set_default_values(PDA_Parameters*);
extern unsigned char prepare_pda(const PDA_Parameters*);
extern void setup_dynamic_range(const double /* range */);
extern double pda(const int[] /* frame */);
extern double pda_prom(const int[] /* frame */, double* /* prom */);
extern double pda_wahm(const int[] /* frame */, double* /* wahm */);
extern double pda_prom_wahm(const int[] /* frame */, double* /* prom */, double* /* wahm */);
/* Same as pda(), but also tells how much the returned F0 can be trusted: the power of its
 * harmonics divided by all the remaining power in the spectrum, in dB (not in the paper).
 * It is -HUGE_VAL when no F0 is found. To show only reliable readings, ignore those below a
 * cutoff. With noise_aware set, at 44.1 kHz, about 5 dB works for 4096-sample frames and
 * about 10 dB for 2048. Other settings need their own cutoff. */
extern double pda_confidence(const int[] /* frame */, double* /* confidence */);
/* Gives not only the winner, but every F0 candidate of the frame. Fills the array with up to
 * max_cands candidates and returns how many there are, which is 0 when no F0 is found.
 * The first is the winner, i.e., the one the other functions return. The others follow by
 * descending prominence. An array of max_submult elements is always enough for all of them.
 *
 * As in the paper, the candidates are the submultiples of the frequency of the strongest
 * partial. Thus, a note is a candidate only if the strongest partial is one of its harmonics.
 * Conversely, any tone yields candidates below it, such as an octave down. Their
 * prominence and confidence may match those of the winner. Their wahm tells them apart, since
 * it is usually much lower, due to the missing harmonics. */
extern unsigned short pda_candidates(const int[] /* frame */, PDA_Candidate[] /* cands */,
                                     const unsigned short /* max_cands */);
extern void finalize_pda();

#endif /*MITRE_PDA_H_*/
