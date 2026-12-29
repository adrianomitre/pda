#ifndef MITRE_PDA_MULTI_H_
#define MITRE_PDA_MULTI_H_

/* The 2006 method over several frame lengths (and, optionally, several pitch slopes).
 *
 * pda.c is not used nor changed by this file, and may be linked along with it.
 * What differs from pda.c, for each frame:
 *   1. Five frame lengths are analyzed, 768 to 3072 samples. Each gives its best candidate, and
 *      the largest prominence, scaled by a power of the frame length, gives the answer.
 *   2. The level threshold follows the noise floor of the frame, instead of being fixed.
 *   3. A partial counts less the farther it is from the exact harmonic, and candidates are ranked by
 *      prominence times a power of the mean magnitude, instead of the two steps with beta.
 *   4. With use_slopes, each length is also read along 12 pitch slopes (time warping).
 * The harmonic weights are the original ones. */

typedef struct pda_multi_parameters_t PDA_Multi_Parameters;

struct pda_multi_parameters_t {
	unsigned int  sample_rate; /* only 44100 is supported, the one it was fitted and tested at */
	unsigned int  bit_depth;   /* 8, 16 or 24 */
	unsigned char use_slopes;  /* 0: 5 spectra per frame; 1: 65, for pitch that moves fast */
};

typedef struct pda_multi_result_t PDA_Multi_Result;

struct pda_multi_result_t {
	double         f0;        /* in Hertz, 0 if there is no answer */
	double         score;     /* what the lengths and slopes were compared by */
	unsigned short frame_len; /* the length that won */
	double         slope;     /* relative change of the pitch over half of that frame, -0.5 to 0.5 */
};

/* samples expected by pda_multi, centered on the instant of interest
 * (fill with zeros what lies outside the recording) */
#define PDA_MULTI_FRAME_LEN 4352

extern void set_default_multi_values(PDA_Multi_Parameters*);
extern unsigned char prepare_pda_multi(const PDA_Multi_Parameters*); /* 0 if fine */
extern double pda_multi(const int[] /* frame */);
extern double pda_multi_result(const int[] /* frame */, PDA_Multi_Result*);
extern void finalize_pda_multi(void);

#endif /*MITRE_PDA_MULTI_H_*/
