/* Opt-in noise-aware detection and confidence, which are not part of the paper. */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

#include "pda/pda.h"

#define FRAME_SIZE 4096

const static double TWO_PI = 6.283185307179586476925286766559;
const static double SAMPLE_RATE = 44100;
const static double F0 = 220;
const static double MIN_CONFIDENCE = 5; /* in dB, suitable for 4096-sample frames at 44.1 kHz */

/* uniform white noise in [-1,1], reproducible on any platform */
static double noise(void) {
	static unsigned long state = 1;
	state = (state * 1103515245UL + 12345UL) & 0x7fffffffUL;
	return state / 1073741823.5 - 1;
}

/* harmonic tone, with harmonics decaying as 1/h, plus noise */
static void synthesize(int frame[], const double tone_amp, const double noise_amp) {
	unsigned int i, h;
	double sample;

	for (i = 0; i < FRAME_SIZE; ++i) {
		sample = noise_amp * noise();
		for (h = 1; h <= 8; ++h) {
			sample += tone_amp / h * sin(TWO_PI * F0 * h * i / SAMPLE_RATE);
		}
		frame[i] = floor(sample + 0.5);
	}
}

int main(void) {
	PDA_Parameters params;
	int frame[FRAME_SIZE];
	double fund_frq, confidence;

	set_default_values(&params);
	params.frame_len = FRAME_SIZE;
	params.noise_aware = 1;

	if (prepare_pda(&params)) return EXIT_FAILURE;

	/* clear tone: right F0, high confidence */
	synthesize(frame, 8000, 800);
	fund_frq = pda_confidence(frame, &confidence);
	printf("tone:       %.2f Hz, confidence %.1f dB\n", fund_frq, confidence);
	assert(fabs(fund_frq - F0) <= 0.1);
	assert(confidence >= MIN_CONFIDENCE);

	/* the same, 40 dB quieter: detection follows the level of the frame */
	synthesize(frame, 80, 8);
	fund_frq = pda_confidence(frame, &confidence);
	printf("quiet tone: %.2f Hz, confidence %.1f dB\n", fund_frq, confidence);
	assert(fabs(fund_frq - F0) <= 0.1);
	assert(confidence >= MIN_CONFIDENCE);

	/* only noise: an F0 may be returned, but its confidence is low */
	synthesize(frame, 0, 800);
	fund_frq = pda_confidence(frame, &confidence);
	printf("noise:      %.2f Hz, confidence %.1f dB\n", fund_frq, confidence);
	assert(confidence < MIN_CONFIDENCE);

	/* silence: no F0 */
	synthesize(frame, 0, 0);
	fund_frq = pda_confidence(frame, &confidence);
	printf("silence:    %.2f Hz, confidence %.1f dB\n", fund_frq, confidence);
	assert(fund_frq == 0);
	assert(confidence < MIN_CONFIDENCE);

	finalize_pda();

	return EXIT_SUCCESS;
}
