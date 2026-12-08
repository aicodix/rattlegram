/*
Sync detection in the frequency domain

Copyright 2026 Ahmet Inan <inan@aicodix.de>
*/

#pragma once

#include "fft.hh"
#include "unit_circle.hh"

// Drop-in replacement for the Schmidl & Cox correlator, after the sync detection of robusto.
// The sync symbol repeats every symbol_len samples, a symbol of two identical halves, so within
// it the tones only fall on even bins of an FFT twice as long. Every symbol_len samples it takes
// a Hann window over the last two halves at search_pos and an FFT of it, which keeps the tones
// apart, as the window only spreads a bin to its neighbours and hides the step where the end of
// a misaligned window wraps around to its start. Mixing is a shift of the bins: it sums the ratio
// of adjacent tones, two bins apart, times their known ratio for every shift by a bin, half a tone,
// over the whole spectrum at once with a circular correlation, so it finds a carrier anywhere.
// Dividing instead of multiplying keeps strong tones, as from a carrier or speech, from dominating,
// and the phase of the sum gives the timing modulo half a symbol. It keeps the best window until
// the next is worse, then picks the start among the candidates within half a symbol of that window
// by the correlation of the two halves, which also gives the fraction of a tone of the CFO.
// Unlike Schmidl & Cox, whose metric is bounded by the SNR over the whole bandwidth of the input,
// only the tones count, so it doesn't lose sensitivity at higher sample rates. Searching all
// shifts lets noise reach a metric of about 0.36 at 48000 Hz, and tones, chirps, hum and
// harmonics stay below 0.34, so the threshold is 0.4. A clean sync gives about one.
// carrier_range() limits the search to carriers between two frequencies, which keeps signals
// outside of it, such as ultrasonic ones, from being found. If the ratios that range reads fit
// into half the spectrum, it only takes those ratios and searches the shifts directly, as two
// plain dot products with the real kernel, instead of the circular correlation over all of them.
template<typename value, typename cmplx, int search_pos, int symbol_len, int guard_len>
class FrequencySync {
	typedef DSP::Const<value> Const;
	static const int fft_len = 2 * symbol_len;
	static_assert(search_pos >= 2 * symbol_len, "the candidates reach before the samples");
	DSP::FastFourierTransform<fft_len, cmplx, -1> fwd;
	DSP::FastFourierTransform<fft_len, cmplx, 1> bwd;
	value win[fft_len];
	cmplx tmp0[fft_len], tmp1[fft_len];
	cmplx kern[fft_len];
	// the known ratios from the first to the last tone pair, real as the tones are BPSK
	value kern_real[symbol_len];
	// the real and imaginary parts of the ratios of the even and of the odd bins from the first one
	// the direct search reads, so a shift reads every second bin as contiguous arrays
	value ratio_re[2][symbol_len / 2], ratio_im[2][symbol_len / 2];
	// the half bin of the first tone pair, and the number of pairs up to the last
	int kern_first = 0, kern_len = 0;
	value pairs = 0;
	bool direct = false;
	value threshold;
	value metric_max = 0;
	cmplx sum_max = 0;
	int shift_max = 0;
	// the shifts the search reads, in bins of fft_len
	int shift_low = -symbol_len, shift_high = symbol_len - 1;
	int hop = 0;

	static int bin(int carrier) {
		return (carrier + fft_len) % fft_len;
	}

	static cmplx demod_or_erase(cmplx curr, cmplx prev) {
		if (norm(prev) > value(0)) {
			cmplx cons = curr / prev;
			if (norm(cons) < value(4))
				return cons;
		}
		return 0;
	}

	// correlation of the half at pos with the one after it
	static cmplx repetition(const cmplx *samples, int pos) {
		cmplx P = 0;
		for (int i = 0; i < symbol_len; ++i)
			P += samples[pos + i] * conj(samples[pos + symbol_len + i]);
		return P;
	}

public:
	int symbol_pos = 0;
	value cfo_rad = 0;
	value frac_cfo = 0;
	value metric = 0;

	// sequence holds the known ratio of each tone to the one before it, at the bin of that tone in an FFT
	// of half a symbol, as for the Schmidl & Cox correlator, and sums to the number of tone pairs
	FrequencySync(const cmplx *sequence, value threshold = value(0.4)) : threshold(threshold) {
		for (int i = 0; i < fft_len; ++i)
			win[i] = value(0.5) - value(0.5) * DSP::UnitCircle<value>::cos(i, fft_len);
		for (int i = 0; i < fft_len; ++i)
			tmp0[i] = 0;
		for (int i = 0; i < symbol_len; ++i) {
			tmp0[2 * i] = sequence[i];
			pairs += norm(sequence[i]) > value(0);
		}
		int last = 0;
		for (int i = -symbol_len / 2; i < symbol_len / 2; ++i) {
			if (norm(sequence[(i + symbol_len) % symbol_len]) > value(0)) {
				if (!kern_len)
					kern_first = i;
				kern_len = 1;
				last = i;
			}
		}
		kern_len = last - kern_first + 1;
		for (int i = 0; i < kern_len; ++i)
			kern_real[i] = sequence[(kern_first + i + symbol_len) % symbol_len].real() / pairs;
		fwd(kern, tmp0);
		// with the scale of the inverse FFT and the number of pairs, the metric is one for a clean sync
		for (int i = 0; i < fft_len; ++i)
			kern[i] = conj(kern[i]) / value(fft_len * pairs);
	}

	// carriers from min_rad to max_rad, the whole spectrum if that covers it, which is the default
	void carrier_range(value min_rad, value max_rad) {
		shift_low = std::floor(min_rad * fft_len / Const::TwoPi());
		shift_high = std::ceil(max_rad * fft_len / Const::TwoPi());
		if (shift_low < -symbol_len || shift_high > symbol_len - 1 || shift_low > shift_high) {
			shift_low = -symbol_len;
			shift_high = symbol_len - 1;
		}
		direct = shift_high - shift_low + 2 * kern_len <= symbol_len;
	}

	bool operator()(const cmplx *samples) {
		if (++hop < symbol_len)
			return false;
		hop = 0;

		for (int i = 0; i < fft_len; ++i)
			tmp1[i] = win[i] * samples[search_pos + i];
		fwd(tmp0, tmp1);
		int shift = 0;
		cmplx best = 0;
		if (direct) {
			// the tone before is a whole tone, two bins, lower
			int first = shift_low + 2 * kern_first;
			for (int i = 0; i < shift_high - shift_low + 2 * kern_len; ++i) {
				cmplx r = demod_or_erase(tmp0[bin(first + i)], tmp0[bin(first + i - 2)]);
				ratio_re[i & 1][i >> 1] = r.real();
				ratio_im[i & 1][i >> 1] = r.imag();
			}
			for (int i = 0; i <= shift_high - shift_low; ++i) {
				const value *re = ratio_re[i & 1] + (i >> 1);
				const value *im = ratio_im[i & 1] + (i >> 1);
				value sum_re = 0, sum_im = 0;
				for (int k = 0; k < kern_len; ++k) {
					sum_re += kern_real[k] * re[k];
					sum_im += kern_real[k] * im[k];
				}
				cmplx sum(sum_re, sum_im);
				if (norm(sum) > norm(best)) {
					best = sum;
					shift = shift_low + i;
				}
			}
		} else {
			for (int i = 0; i < fft_len; ++i)
				tmp1[i] = demod_or_erase(tmp0[i], tmp0[bin(i - 2)]);
			fwd(tmp0, tmp1);
			for (int i = 0; i < fft_len; ++i)
				tmp0[i] *= kern[i];
			bwd(tmp1, tmp0);
			for (int i = shift_low; i <= shift_high; ++i) {
				if (norm(tmp1[bin(i)]) > norm(best)) {
					best = tmp1[bin(i)];
					shift = i;
				}
			}
		}
		metric = abs(best);

		// keep the best window until the next one is worse
		if (metric > threshold && metric > metric_max) {
			metric_max = metric;
			sum_max = best;
			shift_max = shift;
			return false;
		}
		if (metric_max == value(0))
			return false;
		metric_max = 0;

		// the best window started a hop ago, offset samples after the start of a half
		int start = search_pos - symbol_len;
		int offset = std::nearbyint(arg(sum_max) * symbol_len / Const::TwoPi());
		offset = (offset + symbol_len) % symbol_len;
		// the window may also lie before or after the sync, as silence before it and the
		// guard interval after it look just as clean, so look half a symbol either way
		int earliest = start - symbol_len, latest = start + symbol_len;
		int pos = 0;
		cmplx P = 0;
		for (int cand = earliest + ((start - offset - earliest) % symbol_len + symbol_len) % symbol_len; cand <= latest; cand += symbol_len) {
			cmplx Q = repetition(samples, cand);
			if (norm(Q) > norm(P)) {
				pos = cand;
				P = Q;
			}
		}
		if (norm(P) <= value(0))
			return false;
		symbol_pos = pos;

		// the correlation only knows the CFO modulo a tone, the search knows it within a quarter of a tone
		value tone = Const::TwoPi() / value(symbol_len);
		frac_cfo = - arg(P) / value(symbol_len);
		value coarse = shift_max * tone / value(2);
		cfo_rad = frac_cfo + tone * std::nearbyint((coarse - frac_cfo) / tone);
		if (cfo_rad >= Const::Pi())
			cfo_rad -= Const::TwoPi();
		return true;
	}
};
