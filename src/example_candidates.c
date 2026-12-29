/* Every F0 candidate of a frame, not only the winner. */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

#include "pda/pda.h"

#define FRAME_SIZE 4096
#define MAX_CANDS 20 /* the default max_submult */

const static double TWO_PI = 6.283185307179586476925286766559;
const static double SAMPLE_RATE = 44100;
const static double F0 = 220;

int main(void) {
	PDA_Parameters params;
	PDA_Candidate cands[MAX_CANDS];
	int frame[FRAME_SIZE];
	unsigned short n, i, octave_down = 0;

	/* tone whose second harmonic is much stronger than the others, so that the winner is an
	 * octave above the F0 */
	for (i = 0; i < FRAME_SIZE; ++i) {
		frame[i] = floor(30 * sin(TWO_PI * F0 * i / SAMPLE_RATE)
		                 + 8000 * sin(TWO_PI * 2 * F0 * i / SAMPLE_RATE)
		                 + 800 * sin(TWO_PI * 4 * F0 * i / SAMPLE_RATE) + 0.5);
	}

	set_default_values(&params);
	params.frame_len = FRAME_SIZE;
	params.noise_aware = 1;
	assert(params.max_submult <= MAX_CANDS);

	if (prepare_pda(&params)) return EXIT_FAILURE;

	n = pda_candidates(frame, cands, MAX_CANDS);
	for (i = 0; i < n; ++i) {
		printf("%8.3f Hz, prominence %6.2f, wahm %5.2f, confidence %5.1f dB\n",
		       cands[i].f0, cands[i].prom, cands[i].wahm, cands[i].confidence);
		if (fabs(cands[i].f0 - F0) <= 0.1) octave_down = i;
	}

	/* the winner comes first, and is what pda() returns */
	assert(n > 0);
	assert(cands[0].f0 == pda(frame));
	assert(fabs(cands[0].f0 - 2 * F0) <= 0.1);

	/* the F0 is also there, for a caller which already knows the note */
	assert(octave_down > 0);

	/* the others are sorted by prominence */
	for (i = 2; i < n; ++i) assert(cands[i].prom <= cands[i-1].prom);

	finalize_pda();

	return EXIT_SUCCESS;
}
