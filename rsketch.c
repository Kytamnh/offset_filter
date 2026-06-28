#include "rsketch.h"
#include <assert.h>
#include "rh_kvec.h"
#include <math.h>
#include <float.h>

static inline uint64_t hash64(uint64_t key, uint64_t mask){
    key = (~key + (key << 21)) & mask; // key = (key << 21) - key - 1;
    key = key ^ key >> 24;
    key = ((key + (key << 3)) + (key << 8)) & mask; // key * 265
    key = key ^ key >> 14;
    key = ((key + (key << 2)) + (key << 4)) & mask; // key * 21
    key = key ^ key >> 28;
    key = (key + (key << 31)) & mask;
    return key;
}

uint32_t dynamic_quantize(float signal,
                          float fine_min,
                          float fine_max,
                          float fine_range,
                          uint32_t n_buckets)
{
    if (n_buckets == 0) return 0;

    float nb_f = (float)n_buckets * fine_range + 0.5f;
    int32_t n_fine_i = (int32_t)nb_f;
    if (n_fine_i < 1) n_fine_i = 1;
    if ((uint32_t)n_fine_i > n_buckets) n_fine_i = (int32_t)n_buckets;
    uint32_t n_fine = (uint32_t)n_fine_i;
    uint32_t n_low  = (n_buckets - n_fine) / 2;
    uint32_t n_high = n_buckets - n_fine - n_low;

    float lo_in = -3.0f, hi_in = 3.0f;
    if (signal < fine_min) {
        if (n_low == 0) return 0;
        float denom = fine_min - lo_in;
        float t = (denom > 0.0f) ? (signal - lo_in) / denom : 0.0f;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
        uint32_t b = (uint32_t)(t * n_low);
        if (b >= n_low) b = n_low - 1;
        return b;
    } else if (signal <= fine_max) {
        float denom = fine_max - fine_min;
        float t = (denom > 0.0f) ? (signal - fine_min) / denom : 0.0f;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
        uint32_t b = (uint32_t)(t * n_fine);
        if (b >= n_fine) b = n_fine - 1;
        return n_low + b;
    } else {
        if (n_high == 0) return n_buckets - 1;
        float denom = hi_in - fine_max;
        float t = (denom > 0.0f) ? (signal - fine_max) / denom : 1.0f;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
        uint32_t b = (uint32_t)(t * n_high);
        if (b >= n_high) b = n_high - 1;
        return n_low + n_fine + b;
    }
}

void ri_sketch_min(void *km,
				   const float* s_values,
				   uint32_t id,
				   int strand,
				   uint32_t len,
				   int diff,
				   int w,
				   int e,
				   uint32_t quant_bit,
				   uint32_t n_buckets,
				   int k,
				   float fine_min,
				   float fine_max,
				   float fine_range,
				   mm128_v *p,
				   short out)
{
	assert(len > 0 && (w > 0 && w < 256) && (uint32_t)e*quant_bit <= 64);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U<<quant_bit));

	int j, buf_pos, min_pos;
	mm128_t buf[256], min = { UINT64_MAX, UINT64_MAX };

	(void)k; // span is constant per index; carried via ri->k + ri->e - 1 downstream

	const uint32_t total_bits = (uint32_t)e * quant_bit;
	const uint64_t id_shift = (uint64_t)id<<RI_ID_SHIFT, mask = UINT64_MAX;
	const uint64_t mask_events = total_bits >= 64 ? UINT64_MAX : ((1ULL<<total_bits)-1ULL);
	const uint64_t mask_quant_bit = (1ULL<<quant_bit)-1;

	memset(buf, 0xff, w * 16);
	rh_kv_resize(mm128_t, km, *p, p->n + len/w);

	int sigBufFull = 0;
	uint32_t f_pos, l, sigBufPos = 0;
	uint32_t l_sigpos = 0; //last signal position
	uint32_t f_tmpQuantSignal = 0;
	uint64_t quantVal = 0;

	mm128_t sigBuf[e];
	memset(sigBuf, 0, e*sizeof(mm128_t));

	uint32_t prev_quant_for_diff = UINT32_MAX;

    for (f_pos = l = buf_pos = min_pos = 0; f_pos < len; ++f_pos) {
		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff=-1 disables filtering. */
		if(f_pos > 0 && diff >= 0) {
			int qdiff = (int)f_tmpQuantSignal - (int)prev_quant_for_diff;
			if(qdiff < 0) qdiff = -qdiff;
			if(qdiff <= diff) continue;
		}

		l++;
		mm128_t info = { UINT64_MAX, UINT64_MAX };
		l_sigpos = f_pos;
		prev_quant_for_diff = f_tmpQuantSignal;

		quantVal = (quantVal<<quant_bit|f_tmpQuantSignal)&mask_events;

		sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
		if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}
		sigBuf[sigBufPos].x = hash64(quantVal, mask);

		if(!sigBufFull) continue;

		info.x = sigBuf[sigBufPos].x;
		info.y = sigBuf[sigBufPos].y;

		buf[buf_pos] = info; // need to do this here as appropriate buf_pos and buf[buf_pos] are needed below
		if (l == w + e - 1 && min.x != UINT64_MAX) { // special case for the first window - because identical k-mers are not stored yet
			for (j = buf_pos + 1; j < w; ++j)
				if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
			for (j = 0; j < buf_pos; ++j)
				if (min.x == buf[j].x && buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, buf[j]);
		}
		if (info.x <= min.x) { // a new minimum; then write the old min
			if (l >= w + e && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
			min = info, min_pos = buf_pos;
		} else if (buf_pos == min_pos) { // old min has moved outside the window
			if (l >= w + e - 1 && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
			for (j = buf_pos + 1, min.x = UINT64_MAX; j < w; ++j) // the two loops are necessary when there are identical k-mers
				if (min.x >= buf[j].x) min = buf[j], min_pos = j; // >= is important s.t. min is always the closest e-mer
			for (j = 0; j <= buf_pos; ++j)
				if (min.x >= buf[j].x) min = buf[j], min_pos = j;
			if (l >= w + e - 1 && min.x != UINT64_MAX) { // write identical k-mers
				for (j = buf_pos + 1; j < w; ++j) // these two loops make sure the output is sorted
					if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
				for (j = 0; j <= buf_pos; ++j)
					if (min.x == buf[j].x && min.y != buf[j].y) rh_kv_push(mm128_t, km, *p, buf[j]);
			}
		}
		if (++buf_pos == w) buf_pos = 0;
    }
	if (min.x != UINT64_MAX)
		rh_kv_push(mm128_t, km, *p, min);
}

void ri_sketch_reg(void *km,
				   const float* s_values,
				   uint32_t id,
				   int strand,
				   uint32_t len,
				   int diff,
				   int e,
				   uint32_t quant_bit,
				   uint32_t n_buckets,
				   int k,
				   float fine_min,
				   float fine_max,
				   float fine_range,
				   mm128_v *p,
				   short out){

	assert(len > 0 && (uint32_t)e*quant_bit <= 64);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U<<quant_bit));

	uint32_t span = k+e-1;

	const uint32_t total_bits = (uint32_t)e * quant_bit;
	const uint64_t id_shift = (uint64_t)id<<RI_ID_SHIFT, mask = UINT64_MAX;
	const uint64_t mask_events = total_bits >= 64 ? UINT64_MAX : ((1ULL<<total_bits)-1ULL);
	const uint64_t mask_quant_bit = (1ULL<<quant_bit)-1;

	int sigBufFull = 0;
	uint32_t f_pos = 0, sigBufPos = 0, l_sigpos = 0; //last signal position
	uint32_t f_tmpQuantSignal = 0;
	uint64_t quantVal = 0;

	if(!out)rh_kv_resize(mm128_t, km, *p, p->n + len-span-1);

	mm128_t sigBuf[e];
	memset(sigBuf, 0, e*sizeof(mm128_t));

	//First quantization is done here
	l_sigpos = f_pos;
	f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;
	uint32_t prev_quant_for_diff = f_tmpQuantSignal;
	if(out) fprintf(stdout, "%u", f_tmpQuantSignal);
	sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
	if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}
	quantVal = f_tmpQuantSignal&mask_events;
	sigBuf[sigBufPos].x = hash64(quantVal, mask);
	if(sigBufFull && !out) rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);

    for (f_pos = 1; f_pos < len; ++f_pos) {
		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff=-1 disables filtering. */
		if(diff >= 0) {
			int qdiff = (int)f_tmpQuantSignal - (int)prev_quant_for_diff;
			if(qdiff < 0) qdiff = -qdiff;
			if(qdiff <= diff) continue;
		}

		l_sigpos = f_pos;
		prev_quant_for_diff = f_tmpQuantSignal;
		if(out) fprintf(stdout, ",%u", f_tmpQuantSignal);

		sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
		if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}

		quantVal = (quantVal<<quant_bit|f_tmpQuantSignal)&mask_events;
		sigBuf[sigBufPos].x = hash64(quantVal, mask);

		if(!sigBufFull) continue;

		if(!out)rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);
    }
}

void ri_sketch_reg_rev(void *km,
					   const float* s_values,
					   uint32_t id,
					   int strand,
					   uint32_t len,
					   int diff,
					   int e,
					   uint32_t quant_bit,
					   uint32_t n_buckets,
					   int k,
					   float fine_min,
				   	   float fine_max,
				   	   float fine_range,
					   mm128_v *p,
					   short out)
{
	assert(len > 0 && (uint32_t)e*quant_bit <= 64-RI_HASH_SHIFT);
	assert(n_buckets >= 1 && n_buckets <= (uint32_t)(1U<<quant_bit));

	uint32_t span = k+e-1;
	const uint64_t id_shift = (uint64_t)id<<RI_ID_SHIFT, mask = (1ULL<<32)-1, mask_events = (1ULL<<(quant_bit*e))-1, mask_quant_bit = (1ULL<<quant_bit)-1;

	int sigBufFull = 0, streak = 1;
	uint32_t f_pos = 0, r_pos = len-1, sigBufPos = 0, l_sigpos = 0; //last signal position
	uint32_t f_tmpQuantSignal = 0, r_tmpQuantSignal = 0;
	uint64_t quantVal = 0;

	if(!out)rh_kv_resize(mm128_t, km, *p, p->n + len-span-1);

	mm128_t sigBuf[e];
	memset(sigBuf, 0, e*sizeof(mm128_t));

	//First quantization is done here
	l_sigpos = f_pos;
	f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;
	if(out) fprintf(stdout, "%u", f_tmpQuantSignal);
	sigBuf[sigBufPos].y = id_shift | ((uint32_t)(len-f_pos-1))<<RI_POS_SHIFT | strand;
	if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}
	quantVal = f_tmpQuantSignal&mask_events;
	sigBuf[sigBufPos].x = quantVal;
	if(sigBufFull && !out && streak >= e) rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);

    for (f_pos = 1; f_pos < len; ++f_pos) {
		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff=-1 disables filtering. */
		if(diff >= 0) {
			uint32_t prev_q = dynamic_quantize(s_values[l_sigpos], fine_min, fine_max, fine_range, n_buckets)&mask_quant_bit;
			int qdiff = (int)f_tmpQuantSignal - (int)prev_q;
			if(qdiff < 0) qdiff = -qdiff;
			if(qdiff <= diff) {streak = 0; continue;}
		}

		l_sigpos = f_pos;
		if(out) fprintf(stdout, ",%u", f_tmpQuantSignal);

		// sigBuf[sigBufPos].y = id_shift | ((uint32_t)(len-f_pos-1))<<RI_POS_SHIFT | strand;
		sigBuf[sigBufPos].y = id_shift | (uint32_t)f_pos<<RI_POS_SHIFT | strand;
		if(++sigBufPos == e) {sigBufFull = 1; sigBufPos = 0;}

		quantVal = (quantVal<<quant_bit|f_tmpQuantSignal)&mask_events;
		streak++;
		sigBuf[sigBufPos].x = quantVal;
		
		if(!sigBufFull) continue;

		if(!out && streak >= e)rh_kv_push(mm128_t, km, *p, sigBuf[sigBufPos]);
    }
	if(out) fprintf(stdout, "\n");
}

void ri_sketch(void *km,
               const float* s_values,
               uint32_t id,
               int strand,
               uint32_t len,
               int diff,
               int w,
               int e,
               int n,
               uint32_t quant_bit,
               uint32_t n_buckets,
               int k,
               float fine_min,
               float fine_max,
               float fine_range,
               mm128_v *p,
			   short out)
{
	if(w) ri_sketch_min(km, s_values, id, strand, len, diff, w, e, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, out);
	else ri_sketch_reg(km, s_values, id, strand, len, diff, e, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, out);
}

void ri_sketch_rev(void *km,
				   const float* s_values,
				   uint32_t id,
				   int strand,
				   uint32_t len,
				   int diff,
				   int w,
				   int e,
				   int n,
				   uint32_t quant_bit,
				   uint32_t n_buckets,
				   int k,
				   float fine_min,
               	   float fine_max,
               	   float fine_range,
				   mm128_v *p,
				   short out)
{
	// if(w) ri_sketch_min(km, s_values, id, strand, len, diff, w, e, q, lq, k, p, out);
	ri_sketch_reg_rev(km, s_values, id, strand, len, diff, e, quant_bit, n_buckets, k, fine_min, fine_max, fine_range, p, out);
}

// -----------------------------------------------------------------------
// Fast offset-filter sketcher (--bin-size INT --overlap 1)
//
// Same quantization, same hash function, same RI_HASH_SHIFT|span layout in
// info.x as the regular ri_sketch_reg / ri_sketch_min -- but info.y is
// repurposed to carry per-seed query event-coordinate bounds
// (q_start, q_end) so the diagonal coverage scan can compute correct
// per-(rid, rev, d_bin) coverage.
//
// Two paths:
//   w == 0  ->  every overlapping e-mer is emitted (no sub-sampling)
//   w  > 0  ->  minimizer: for each window of w consecutive e-mers, only the
//               minimum-hash e-mer is emitted. The selection logic
//               (including tie-emit-on-equal-hash) mirrors ri_sketch_min
//               exactly, so the same minimizer is picked on the reference
//               side and the query side for the same accepted-event
//               sequence.
//
// The caller does ri_idx_get(ri, p->x >> RI_HASH_SHIFT, ...) exactly like
// the regular sketcher's downstream lookup.
// -----------------------------------------------------------------------
static inline uint64_t ri_overlap_pack_q_bounds(uint32_t q_start, uint32_t q_end)
{
	return ((uint64_t)q_end << 32) | (uint64_t)q_start;
}

// w == 0 path: emit every e-mer.
static void ri_sketch_query_overlap_reg(void *km,
                                        const float* s_values,
                                        uint32_t len,
                                        int diff,
                                        int e,
                                        uint32_t quant_bit,
                                        uint32_t n_buckets,
                                        int k,
                                        float fine_min,
                                        float fine_max,
                                        float fine_range,
                                        mm128_v *p)
{
	const uint64_t hash_mask    = UINT64_MAX;
	const uint64_t mask_quant_bit = (1ULL << quant_bit) - 1ULL;
	const uint32_t total_bits   = (uint32_t)e * quant_bit;
	const uint64_t mask_events  = total_bits >= 64 ? UINT64_MAX : ((1ULL << total_bits) - 1ULL);
	uint32_t pos_buf[256];
	int sig_buf_full = 0;
	uint32_t f_pos, pos_buf_pos = 0;
	uint32_t f_tmpQuantSignal = 0;
	uint64_t quantVal = 0;
	uint32_t prev_quant_for_diff = UINT32_MAX;

	(void)k; // span is k+e-1 but no longer stored per-seed; recovered downstream from ri->k + ri->e - 1
	assert(len > 0 && e > 0 && e < 256 && total_bits <= 64);
	memset(pos_buf, 0, (size_t)e * sizeof(uint32_t));
	rh_kv_resize(mm128_t, km, *p, p->n + len);

	for (f_pos = 0; f_pos < len; ++f_pos) {
		mm128_t info;
		uint32_t q_start;

		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets) & mask_quant_bit;

		/* Quantized sig-diff: skip if |quant_diff| <= diff. diff < 0 disables filtering. */
		if (f_pos > 0 && diff >= 0) {
			int qdiff = (int)f_tmpQuantSignal - (int)prev_quant_for_diff;
			if (qdiff < 0) qdiff = -qdiff;
			if (qdiff <= diff) continue;
		}
		prev_quant_for_diff = f_tmpQuantSignal;

		quantVal = (quantVal << quant_bit | f_tmpQuantSignal) & mask_events;

		pos_buf[pos_buf_pos] = f_pos;
		if (++pos_buf_pos == (uint32_t)e) { sig_buf_full = 1; pos_buf_pos = 0; }
		if (!sig_buf_full) continue;

		q_start = pos_buf[pos_buf_pos];
		info.x = hash64(quantVal, hash_mask);
		info.y = ri_overlap_pack_q_bounds(q_start, f_pos);
		rh_kv_push(mm128_t, km, *p, info);
	}
}

// w > 0 path: minimizer over each sliding window of w e-mers. Mirrors
// ri_sketch_min's selection and tie-handling logic; differs only in that
// info.y holds (q_end << 32) | q_start rather than (id<<32)|pos|strand.
static void ri_sketch_query_overlap_min(void *km,
                                        const float* s_values,
                                        uint32_t len,
                                        int diff,
                                        int w,
                                        int e,
                                        uint32_t quant_bit,
                                        uint32_t n_buckets,
                                        int k,
                                        float fine_min,
                                        float fine_max,
                                        float fine_range,
                                        mm128_v *p)
{
	const uint64_t hash_mask    = UINT64_MAX;
	const uint64_t mask_quant_bit = (1ULL << quant_bit) - 1ULL;
	const uint32_t total_bits   = (uint32_t)e * quant_bit;
	const uint64_t mask_events  = total_bits >= 64 ? UINT64_MAX : ((1ULL << total_bits) - 1ULL);
	uint32_t pos_buf[256];
	mm128_t  win_buf[256];
	mm128_t  min = { UINT64_MAX, UINT64_MAX };
	int sig_buf_full = 0;
	int j, win_buf_pos = 0, min_pos = 0;
	uint32_t f_pos, pos_buf_pos = 0, l = 0;
	uint32_t f_tmpQuantSignal = 0;
	uint64_t quantVal = 0;
	uint32_t prev_quant_for_diff = UINT32_MAX;

	(void)k; // span no longer stored per-seed (was packed in low bits of info.x)
	assert(len > 0 && e > 0 && e < 256 && w > 0 && w < 256 && total_bits <= 64);
	memset(pos_buf, 0, (size_t)e * sizeof(uint32_t));
	memset(win_buf, 0xff, (size_t)w * sizeof(mm128_t));
	rh_kv_resize(mm128_t, km, *p, p->n + (size_t)(len / (uint32_t)w + 1));

	for (f_pos = 0; f_pos < len; ++f_pos) {
		mm128_t info;
		uint32_t q_start;

		f_tmpQuantSignal = dynamic_quantize(s_values[f_pos], fine_min, fine_max, fine_range, n_buckets) & mask_quant_bit;

		if (f_pos > 0 && diff >= 0) {
			int qdiff = (int)f_tmpQuantSignal - (int)prev_quant_for_diff;
			if (qdiff < 0) qdiff = -qdiff;
			if (qdiff <= diff) continue;
		}
		prev_quant_for_diff = f_tmpQuantSignal;

		// l counts every accepted (post-diff-filter) event so the window
		// thresholds (l == w+e-1, l >= w+e, l >= w+e-1) align exactly with
		// ri_sketch_min on the index side; otherwise query and index pick
		// minimizers over differently-numbered windows.
		l++;

		quantVal = (quantVal << quant_bit | f_tmpQuantSignal) & mask_events;

		pos_buf[pos_buf_pos] = f_pos;
		if (++pos_buf_pos == (uint32_t)e) { sig_buf_full = 1; pos_buf_pos = 0; }
		if (!sig_buf_full) continue;

		q_start = pos_buf[pos_buf_pos];
		info.x = hash64(quantVal, hash_mask);
		info.y = ri_overlap_pack_q_bounds(q_start, f_pos);

		win_buf[win_buf_pos] = info;

		// First-window special: emit identical-hash earlier seeds (tied minimizers)
		if (l == (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
			for (j = win_buf_pos + 1; j < w; ++j)
				if (min.x == win_buf[j].x && win_buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, win_buf[j]);
			for (j = 0; j < win_buf_pos; ++j)
				if (min.x == win_buf[j].x && win_buf[j].y != min.y) rh_kv_push(mm128_t, km, *p, win_buf[j]);
		}

		if (info.x <= min.x) {
			// New candidate minimum -- emit old min first
			if (l >= (uint32_t)(w + e) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
			min = info, min_pos = win_buf_pos;
		} else if (win_buf_pos == min_pos) {
			// Old min has slid out of the window
			if (l >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
			// Find new min in window
			for (j = win_buf_pos + 1, min.x = UINT64_MAX; j < w; ++j)
				if (min.x >= win_buf[j].x) min = win_buf[j], min_pos = j;
			for (j = 0; j <= win_buf_pos; ++j)
				if (min.x >= win_buf[j].x) min = win_buf[j], min_pos = j;
			// Emit tied minimizers
			if (l >= (uint32_t)(w + e - 1) && min.x != UINT64_MAX) {
				for (j = win_buf_pos + 1; j < w; ++j)
					if (min.x == win_buf[j].x && min.y != win_buf[j].y) rh_kv_push(mm128_t, km, *p, win_buf[j]);
				for (j = 0; j <= win_buf_pos; ++j)
					if (min.x == win_buf[j].x && min.y != win_buf[j].y) rh_kv_push(mm128_t, km, *p, win_buf[j]);
			}
		}

		if (++win_buf_pos == w) win_buf_pos = 0;
	}

	if (min.x != UINT64_MAX) rh_kv_push(mm128_t, km, *p, min);
}

void ri_sketch_query_overlap(void *km,
                             const float* s_values,
                             uint32_t len,
                             int diff,
                             int w,
                             int e,
                             uint32_t quant_bit,
                             uint32_t n_buckets,
                             int k,
                             float fine_min,
                             float fine_max,
                             float fine_range,
                             mm128_v *p)
{
	if (w > 0)
		ri_sketch_query_overlap_min(km, s_values, len, diff, w, e, quant_bit, n_buckets, k,
		                            fine_min, fine_max, fine_range, p);
	else
		ri_sketch_query_overlap_reg(km, s_values, len, diff, e, quant_bit, n_buckets, k,
		                            fine_min, fine_max, fine_range, p);
}