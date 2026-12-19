/* @file align.metal
**
**  Apple Metal port of the GPU Adaptive Banded Event Alignment kernels in align.cu
**  (compiled at runtime by f5c_metal.mm). Keep in sync with align.cu.
** @@
******************************************************************************/

#include <metal_stdlib>
using namespace metal;

// must match f5c.h (CACHED_LOG is defined there)
typedef long ptr_t;
typedef struct { ulong start; float length; float mean; float stdv; } event_t;
typedef struct { float level_mean; float level_stdv; float level_log_stdv; } model_t;
typedef struct { float scale; float shift; float var; float log_var; } scalings_t;
typedef struct { int event_idx; int kmer_idx; } EventKmerPair;
typedef struct { int ref_pos; int read_pos; } AlignedPair;

#define ALN_BANDWIDTH 100

inline uint get_rank(char base) {
    if (base == 'A') {
        return 0;
    } else if (base == 'C') {
        return 1;
    } else if (base == 'G') {
        return 2;
    } else if (base == 'T') {
        return 3;
    } else {
        return 0;
    }
}

// return the lexicographic rank of the kmer amongst all strings of
// length k for this alphabet
inline uint get_kmer_rank(device const char* str, uint k) {
    uint r = 0;
    for (uint i = 0; i < k; ++i) {
        r += get_rank(str[k - i - 1]) << (i << 1);
    }
    return r;
}

#define log_inv_sqrt_2pi  -0.918938f // Natural logarithm

#define event_kmer_to_band(ei, ki) (ei + 1) + (ki + 1)
#define band_event_to_offset(bi, ei) band_lower_left[bi].event_idx - (ei)
#define band_kmer_to_offset(bi, ki) (ki) - band_lower_left[bi].kmer_idx
#define is_offset_valid(offset) (offset) >= 0 && (offset) < bandwidth
#define event_at_offset(bi, offset) band_lower_left[(bi)].event_idx - (offset)
#define kmer_at_offset(bi, offset) band_lower_left[(bi)].kmer_idx + (offset)

#define move_down(curr_band)                                                   \
    { curr_band.event_idx + 1, curr_band.kmer_idx }
#define move_right(curr_band)                                                  \
    { curr_band.event_idx, curr_band.kmer_idx + 1 }

#define BAND_ARRAY(r, c) ( bands[((r)*(ALN_BANDWIDTH)+(c))] )
#define TRACE_ARRAY(r, c) ( trace[((r)*(ALN_BANDWIDTH)+(c))] )

#define FROM_D  0
#define FROM_U  1
#define FROM_L  2

#define max_gap_threshold  50
#define bandwidth  ALN_BANDWIDTH
#define half_bandwidth  ALN_BANDWIDTH/2

// Metal has no double: this is the ALIGN_KERNEL_FLOAT path of align.cu
#define min_average_log_emission -5.0f
#define epsilon 1e-10f

/************************kernels with 2D thread models*****************/

kernel void align_kernel_pre_2d(device const char* read [[buffer(0)]],
    device const int32_t* read_len [[buffer(1)]], device const ptr_t* read_ptr [[buffer(2)]],
    device const int32_t* n_events [[buffer(3)]],
    device const ptr_t* event_ptr [[buffer(4)]], device const model_t* models [[buffer(5)]],
    constant uint32_t& kmer_size [[buffer(6)]], constant int32_t& n_bam_rec [[buffer(7)]],
    device model_t* model_kmer_caches [[buffer(8)]], device float *bands1 [[buffer(9)]],
    device uint8_t *trace1 [[buffer(10)]], device EventKmerPair* band_lower_left1 [[buffer(11)]],
    uint2 gid [[thread_position_in_grid]]) {

    int i = gid.y;
    int tid = gid.x;

    if (i < n_bam_rec) {
        device const char* sequence = &read[read_ptr[i]];
        int32_t sequence_len = read_len[i];
        device model_t* model_kmer_cache = &model_kmer_caches[read_ptr[i]];
        device float *bands = &bands1[(read_ptr[i]+event_ptr[i])*ALN_BANDWIDTH];
        device uint8_t *trace = &trace1[(read_ptr[i]+event_ptr[i])*ALN_BANDWIDTH];
        device EventKmerPair* band_lower_left = &band_lower_left1[read_ptr[i]+event_ptr[i]];

        int32_t n_kmers = sequence_len - kmer_size + 1;

        float lp_trim = log(0.01f);

        if(tid==0){
            for (int32_t i = 0; i < n_kmers; ++i) {
                device const char* substring = &sequence[i];
                uint32_t kmer_ranks = get_kmer_rank(substring, kmer_size);
                model_kmer_cache[i] = models[kmer_ranks];
            }
        }

        if(tid<bandwidth){
            for (int32_t i = 0; i < 3; i++) {
                    BAND_ARRAY(i,tid) = -INFINITY;
            }
        }

        if(tid==0){
            // initialize range of first two bands
            band_lower_left[0].event_idx = half_bandwidth - 1;
            band_lower_left[0].kmer_idx = -1 - half_bandwidth;
            band_lower_left[1] = move_down(band_lower_left[0]);

            int start_cell_offset = band_kmer_to_offset(0, -1);
            BAND_ARRAY(0,start_cell_offset) = 0.0f;

            // band 1: first event is trimmed
            int first_trim_offset = band_event_to_offset(1, 0);
            BAND_ARRAY(1,first_trim_offset) = lp_trim;
            TRACE_ARRAY(1,first_trim_offset) = FROM_U;
        }
    }
}


#define band_event_to_offset_shm(bi, ei) band_lower_left_shm[bi].event_idx - (ei)
#define band_kmer_to_offset_shm(bi, ki) (ki) - band_lower_left_shm[bi].kmer_idx

#define event_at_offset_shm(bi, offset) band_lower_left_shm[(bi)].event_idx - (offset)
#define kmer_at_offset_shm(bi, offset) band_lower_left_shm[(bi)].kmer_idx + (offset)

#define BAND_ARRAY_SHM(r, c) ( bands_shm[(r)][(c)] )

#define SYNC() threadgroup_barrier(mem_flags::mem_threadgroup | mem_flags::mem_device)

// dispatched with exactly ALN_BANDWIDTH threads per threadgroup and one threadgroup per read,
// so that every thread of a threadgroup reaches the barriers (unlike align.cu, which uses 128)
kernel void align_kernel_core_2d_shm(device const int32_t* read_len [[buffer(0)]],
    device const ptr_t* read_ptr [[buffer(1)]],
    device const event_t* event_table [[buffer(2)]], device const int32_t* n_events1 [[buffer(3)]],
    device const ptr_t* event_ptr [[buffer(4)]],
    device const scalings_t* scalings [[buffer(5)]], constant int32_t& n_bam_rec [[buffer(6)]],
    device const model_t* model_kmer_caches [[buffer(7)]], constant uint32_t& kmer_size [[buffer(8)]],
    device float *band [[buffer(9)]], device uint8_t *traces [[buffer(10)]],
    device EventKmerPair* band_lower_lefts [[buffer(11)]],
    uint2 gid [[thread_position_in_grid]]) {

    int i = gid.y;
    int offset = gid.x;

    threadgroup float  bands_shm[3][ALN_BANDWIDTH];
    threadgroup EventKmerPair  band_lower_left_shm[3];

    if (i < n_bam_rec && offset<ALN_BANDWIDTH) {

        int32_t sequence_len = read_len[i];
        device const event_t* events = &event_table[event_ptr[i]];
        int32_t n_event = n_events1[i];
        scalings_t scaling = scalings[i];
        device const model_t* model_kmer_cache = &model_kmer_caches[read_ptr[i]];
        device float *bands = &band[(read_ptr[i]+event_ptr[i])*ALN_BANDWIDTH];
        device uint8_t *trace = &traces[(read_ptr[i]+event_ptr[i])*ALN_BANDWIDTH];
        device EventKmerPair* band_lower_left = &band_lower_lefts[read_ptr[i]+event_ptr[i]];

        int32_t n_events = n_event;
        int32_t n_kmers = sequence_len - kmer_size + 1;

        // transition penalties
        float events_per_kmer = (float)n_events / n_kmers;
        float p_stay = 1 - (1 / (events_per_kmer + 1));

        // setting a tiny skip penalty helps keep the true alignment within the adaptive band
        // this was empirically determined
        float lp_skip = log(epsilon);
        float lp_stay = log(p_stay);
        float lp_step = log(1.0f - exp(lp_skip) - exp(lp_stay));
        float lp_trim = log(0.01f);

        // dp matrix
        int32_t n_rows = n_events + 1;
        int32_t n_cols = n_kmers + 1;
        int32_t n_bands = n_rows + n_cols;

        BAND_ARRAY_SHM(0,offset) = BAND_ARRAY(2,offset);
        BAND_ARRAY_SHM(1,offset) = BAND_ARRAY(1,offset);
        BAND_ARRAY_SHM(2,offset) = BAND_ARRAY(0,offset);

        band_lower_left_shm[0] = band_lower_left[2];
        band_lower_left_shm[1] = band_lower_left[1];
        band_lower_left_shm[2] = band_lower_left[0];

        SYNC();

        // fill in remaining bands
        for (int32_t band_idx = 2; band_idx < n_bands; ++band_idx) {

            if(offset==0){
                // Determine placement of this band according to Suzuki's adaptive algorithm
                // When both ll and ur are out-of-band (ob) we alternate movements
                // otherwise we decide based on scores
                float ll = BAND_ARRAY_SHM((1), 0);
                float ur = BAND_ARRAY_SHM((1),(bandwidth - 1));
                bool ll_ob = ll == -INFINITY;
                bool ur_ob = ur == -INFINITY;

                bool right = false;
                if (ll_ob && ur_ob) {
                    right = band_idx % 2 == 1;
                } else {
                    right = ll < ur; // Suzuki's rule
                }

                if (right) {
                    EventKmerPair moved = move_right(band_lower_left_shm[1]);
                    band_lower_left[band_idx] = band_lower_left_shm[0] = moved;
                } else {
                    EventKmerPair moved = move_down(band_lower_left_shm[1]);
                    band_lower_left[band_idx] = band_lower_left_shm[0] = moved;
                }
                // If the trim state is within the band, fill it in here
                int trim_offset = band_kmer_to_offset_shm(0, -1);
                if (is_offset_valid(trim_offset)) {
                    int32_t event_idx = event_at_offset_shm(0, trim_offset);
                    if (event_idx >= 0 && event_idx < n_events) {
                        BAND_ARRAY_SHM(0,trim_offset) = lp_trim * (event_idx + 1);
                        TRACE_ARRAY(band_idx,trim_offset) = FROM_U;
                    } else {
                        BAND_ARRAY_SHM(0,trim_offset) = -INFINITY;
                    }
                }
            }
            SYNC();

            // Get the offsets for the first and last event and kmer
            // We restrict the inner loop to only these values
            int kmer_min_offset = band_kmer_to_offset_shm(0, 0);
            int kmer_max_offset = band_kmer_to_offset_shm(0, n_kmers);
            int event_min_offset = band_event_to_offset_shm(0, n_events - 1);
            int event_max_offset = band_event_to_offset_shm(0, -1);

            int min_offset = max(kmer_min_offset, event_min_offset);
            min_offset = max(min_offset, 0);

            int max_offset = min(kmer_max_offset, event_max_offset);
            max_offset = min(max_offset, bandwidth);

            SYNC();

            if(offset>=min_offset && offset< max_offset) {

                int event_idx = event_at_offset_shm(0, offset);
                int kmer_idx = kmer_at_offset_shm(0, offset);

                int offset_up = band_event_to_offset_shm(1, event_idx - 1);
                int offset_left = band_kmer_to_offset_shm(1, kmer_idx - 1);
                int offset_diag = band_kmer_to_offset_shm(2, kmer_idx - 1);

                float up = is_offset_valid(offset_up)
                               ? BAND_ARRAY_SHM(1,offset_up)
                               : -INFINITY;
                float left = is_offset_valid(offset_left)
                                 ? BAND_ARRAY_SHM(1,offset_left)
                                 : -INFINITY;
                float diag = is_offset_valid(offset_diag)
                                 ? BAND_ARRAY_SHM(2,offset_diag)
                                 : -INFINITY;

                // PROFILE path of align.cu
                float unscaledLevel = events[event_idx].mean;
                float scaledLevel = unscaledLevel;
                model_t model = model_kmer_cache[kmer_idx];
                float gp_mean =
                    scaling.scale * model.level_mean + scaling.shift;
                float gp_stdv = model.level_stdv ; //scaling.var = 1;
                float gp_log_stdv = model.level_log_stdv;

                float a = (scaledLevel - gp_mean) / gp_stdv;
                float lp_emission  = log_inv_sqrt_2pi - gp_log_stdv + (-0.5f * a * a);

                float score_d = diag + lp_step + lp_emission;
                float score_u = up + lp_stay + lp_emission;
                float score_l = left + lp_skip;

                float max_score = score_d;
                uint8_t from = FROM_D;

                max_score = score_u > max_score ? score_u : max_score;
                from = max_score == score_u ? FROM_U : from;
                max_score = score_l > max_score ? score_l : max_score;
                from = max_score == score_l ? FROM_L : from;

                BAND_ARRAY_SHM(0,offset) = max_score;
                TRACE_ARRAY(band_idx,offset) = from;
            }

            SYNC();
            BAND_ARRAY(band_idx,offset) = BAND_ARRAY_SHM(0,offset);

            BAND_ARRAY_SHM(2,offset) = BAND_ARRAY_SHM(1,offset);
            BAND_ARRAY_SHM(1,offset) = BAND_ARRAY_SHM(0,offset);
            BAND_ARRAY_SHM(0,offset) = -INFINITY;

            if(offset==0){
                band_lower_left_shm[2]=band_lower_left_shm[1];
                band_lower_left_shm[1]=band_lower_left_shm[0];
            }

            SYNC();
        }
    }
}


// align post kernel (WARP_HACK: one read per 32 threads, REVERSAL_ON_CPU)
kernel void align_kernel_post(device AlignedPair* event_align_pairs [[buffer(0)]],
    device int32_t* n_event_align_pairs [[buffer(1)]],
    device const int32_t* read_len [[buffer(2)]], device const ptr_t* read_ptr [[buffer(3)]],
    device const event_t* event_table [[buffer(4)]], device const int32_t* n_events [[buffer(5)]],
    device const ptr_t* event_ptr [[buffer(6)]],
    device const scalings_t* scalings [[buffer(7)]], constant int32_t& n_bam_rec [[buffer(8)]],
    device const model_t* model_kmer_caches [[buffer(9)]], constant uint32_t& kmer_size [[buffer(10)]],
    device const float *bands1 [[buffer(11)]], device const uint8_t *trace1 [[buffer(12)]],
    device const EventKmerPair* band_lower_left1 [[buffer(13)]],
    uint gid [[thread_position_in_grid]]) {

        int tid = gid;
        int i = tid/32;
        if (i < n_bam_rec && tid%32==0) {

        device AlignedPair* out_2 = &event_align_pairs[event_ptr[i] * 2];
        int32_t sequence_len = read_len[i];
        device const event_t* events = &event_table[event_ptr[i]];
        int32_t n_event = n_events[i];
        scalings_t scaling = scalings[i];
        device const model_t* model_kmer_cache = &model_kmer_caches[read_ptr[i]];
        device const float *bands = &bands1[(read_ptr[i]+event_ptr[i])*ALN_BANDWIDTH];
        device const uint8_t *trace = &trace1[(read_ptr[i]+event_ptr[i])*ALN_BANDWIDTH];
        device const EventKmerPair* band_lower_left = &band_lower_left1[read_ptr[i]+event_ptr[i]];

        int32_t n_events = n_event;
        int32_t n_kmers = sequence_len - kmer_size + 1;

        float lp_trim = log(0.01f);

        // Backtrack to compute alignment
        float sum_emission = 0; // double in align.cu
        float n_aligned_events = 0;

        int outIndex = 0;

        float max_score = -INFINITY;
        int curr_event_idx = 0;
        int curr_kmer_idx = n_kmers - 1;

        // Find best score between an event and the last k-mer. after trimming the remaining evnets
        for (int32_t event_idx = 0; event_idx < n_events; ++event_idx) {
            int band_idx = event_kmer_to_band(event_idx, curr_kmer_idx);
            int offset = band_event_to_offset(band_idx, event_idx);
            if (is_offset_valid(offset)) {
                float s =
                    BAND_ARRAY(band_idx,offset) + (n_events - event_idx) * lp_trim;
                if (s > max_score) {
                    max_score = s;
                    curr_event_idx = event_idx;
                }
            }
        }

        int curr_gap = 0;
        int max_gap = 0;
        while (curr_kmer_idx >= 0 && curr_event_idx >= 0) {
            // emit alignment
            out_2[outIndex].ref_pos = curr_kmer_idx;
            out_2[outIndex].read_pos = curr_event_idx;
            outIndex++;

            // qc stats (PROFILE path of align.cu)
            float unscaledLevel = events[curr_event_idx].mean;
            float scaledLevel = unscaledLevel;
            model_t model = model_kmer_cache[curr_kmer_idx];
            float gp_mean =
                scaling.scale * model.level_mean + scaling.shift;
            float gp_stdv = model.level_stdv ; //scaling.var = 1;
            float gp_log_stdv = model.level_log_stdv;

            float a = (scaledLevel - gp_mean) / gp_stdv;
            float tempLogProb  = log_inv_sqrt_2pi - gp_log_stdv + (-0.5f * a * a);

            sum_emission += tempLogProb;

            n_aligned_events += 1;

            int band_idx = event_kmer_to_band(curr_event_idx, curr_kmer_idx);
            int offset = band_event_to_offset(band_idx, curr_event_idx);

            uint8_t from = TRACE_ARRAY(band_idx,offset);
            if (from == FROM_D) {
                curr_kmer_idx -= 1;
                curr_event_idx -= 1;
                curr_gap = 0;
            } else if (from == FROM_U) {
                curr_event_idx -= 1;
                curr_gap = 0;
            } else {
                curr_kmer_idx -= 1;
                curr_gap += 1;
                max_gap = max(curr_gap, max_gap);
            }
        }

        bool spanned = out_2[outIndex - 1].ref_pos == 0 &&
                    out_2[0].ref_pos == int(n_kmers - 1);

        // QC results
        float avg_log_emission = sum_emission / n_aligned_events;

        if (avg_log_emission < min_average_log_emission || !spanned ||
            max_gap > max_gap_threshold) {
            outIndex = 0;
        }

        n_event_align_pairs[i] = outIndex;

    }
}
