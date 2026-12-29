#include <stdio.h>
#include <math.h>
#include <assert.h>

#include "pda/pda_multi.h"

#define SAMPLE_RATE 44100
static const double TWO_PI = 6.283185307179586476925286766559;

/* fills a frame with ten harmonics whose pitch is f0 at its center and glides at the given rate,
 * in octaves per second */
static void fill(int frame[], const double f0, const double rate) {
	const double k = rate*log(2);
	int i, h;

	for (i = 0; i < PDA_MULTI_FRAME_LEN; ++i) {
		const double t = (double)(i - PDA_MULTI_FRAME_LEN/2)/SAMPLE_RATE;
		const double cycles = k == 0 ? f0*t : f0*(exp(k*t) - 1)/k;
		double sum = 0;
		for (h = 1; h <= 10; ++h) {
			sum += cos(TWO_PI*h*cycles + h*h)/h;
		}
		frame[i] = (int)floor(8000*sum + 0.5);
	}
}

static double cents(const double a, const double b) {
	return fabs(1200*log(a/b)/log(2));
}

int main(void) {
	static int frame[PDA_MULTI_FRAME_LEN];
	PDA_Multi_Parameters params;
	PDA_Multi_Result result;

	set_default_multi_values(&params);
	if (prepare_pda_multi(&params)) {
		return 1;
	}
	fill(frame, 55, 0); /* too low for 1024 samples */
	pda_multi_result(frame, &result);
	printf("steady 55 Hz: %.3f Hz, from %d samples\n", result.f0, result.frame_len);
	assert(cents(result.f0, 55) < 5);
	fill(frame, 330, 0);
	pda_multi_result(frame, &result);
	printf("steady 330 Hz: %.3f Hz, from %d samples\n", result.f0, result.frame_len);
	assert(cents(result.f0, 330) < 1);
	finalize_pda_multi();

	params.use_slopes = 1;
	if (prepare_pda_multi(&params)) {
		return 1;
	}
	fill(frame, 110, 15); /* an octave in 67 ms */
	pda_multi_result(frame, &result);
	printf("glide through 110 Hz: %.3f Hz, from %d samples, slope %g\n", result.f0,
	       result.frame_len, result.slope);
	assert(cents(result.f0, 110) < 25);
	finalize_pda_multi();

	return 0;
}
