#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <malloc.h>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "main.h"
#include "basecalling.h"
#include "streaming.h"
#include "clustering.h"
#include "decoding.h"

using sclock = std::chrono::steady_clock;
static sclock::time_point g_wall_start = sclock::now();
static inline double wall_since(sclock::time_point t0) {
    return std::chrono::duration<double>(sclock::now() - t0).count();
}


void call(std::vector<tile>& tiles,
          int ncycles, int ncol,
          logbook* logger,
          const std::string& savesuffix,
          const std::string& output_prefix,
          int sampledNum, int rand_seed,
          clock_t program_start,
          const fflags& flags,
          const pconfig& pcfg)
{
    int i, j, k;
    int M, N;
    char *message1, *message2;
    double *received_LR1, *received_LR2;
    double temp_zero1 = 0, temp_zero2 = 0;
    double temp_one1 = 0, temp_one2 = 0;
    char *bit_stream_trans1, *bit_stream_trans2;

    int index_N = pcfg.index_n;
    int index_K = pcfg.index_k;
    int n_index_crc = index_N - index_K;
    int n_puncturing = pcfg.n_punc;
    int rank = pcfg.rank;
    int n_shortening = pcfg.n_short;
    int num_oligo = pcfg.num_oligo;
    int NCW = (ncycles - index_N / 2) * 2;

    const bool r2_on       = (pcfg.r2_enable != 0);
    const int  n_pos       = r2_on ? std::max(pcfg.oligo_len, ncycles) : ncycles;
    const int  NCW_total   = r2_on ? (n_pos - index_N / 2) * 2 : NCW;
    const int  n_cif_total = r2_on ? (ncycles + pcfg.i7_index_cycles + pcfg.r2_cycles) : ncycles;
    int        n_msg_lines = 0;

    int MaxIteration = pcfg.max_iter;
    double err_prob = pcfg.err_prob;

    double err_log = log10((1 - err_prob) / err_prob);
    long bit_err_cnt1 = 0, bit_err_cnt2 = 0;
    long ber_true1 = 0, ber_true2 = 0;
    long bit_err = 0, frame_err = 0;
    char *chks;
    long *iter, *iter_bit, *iter_frame, *iter_check;
    int **index_true;
    char **temp_message;
    int *all_index, *index_trueVal;
    int *index_temp, *index_punc;


    std::ofstream throughput_file;
    long zero_ber_stream_cnt = 0;
    {
        std::string tp_filename = output_prefix + "throughput_" + savesuffix
                                + "_RSN" + std::to_string(sampledNum)
                                + "_seed" + std::to_string(rand_seed) + ".csv";
        throughput_file.open(tp_filename.c_str());
        if (throughput_file.is_open()) {
            throughput_file << "cycle,elapsed_sec,zero_ber_stream_count,throughput_stream_per_sec,bit_err_cnt1,bit_err_cnt2,elapsed_wall_sec,frames_ok\n";
        } else {
            fprintf(stderr, "Warning: cannot open throughput log file: %s\n", tp_filename.c_str());
        }
    }


    char pchk_buf[500];
    strncpy(pchk_buf, pcfg.pchk_path.c_str(), sizeof(pchk_buf) - 1);
    pchk_buf[sizeof(pchk_buf) - 1] = '\0';
    read_pchk(pchk_buf);
    M = mod2sparse_rows(H);
    N = mod2sparse_cols(H);
    printf("M = %d, N = %d\n", M, N);

    message1 = (char*)calloc(N - rank, sizeof(char));
    message2 = (char*)calloc(N - rank, sizeof(char));
    all_index = (int*)calloc(N, sizeof(int));
    index_trueVal = (int*)calloc(N, sizeof(int));
    index_true = (int**)calloc(N - n_shortening, sizeof(int*));
    for (i = 0; i < N - n_shortening; i++) index_true[i] = (int*)calloc(index_N, sizeof(int));

    int *save_idx = (int*)calloc(N, sizeof(int));
    std::vector<int> inv_save_idx(num_oligo, -1);

    received_LR1 = (double*)calloc(N, sizeof(double));
    received_LR2 = (double*)calloc(N, sizeof(double));
    bit_stream_trans1 = (char*)calloc(N, sizeof(char));
    bit_stream_trans2 = (char*)calloc(N, sizeof(char));
    chks = (char*)calloc(M, sizeof(char));
    iter = (long*)calloc(MaxIteration + 1, sizeof(long));
    iter_bit = (long*)calloc(MaxIteration + 1, sizeof(long));
    iter_frame = (long*)calloc(MaxIteration + 1, sizeof(long));
    iter_check = (long*)calloc(MaxIteration + 1, sizeof(long));

    temp_message = (char**)calloc(NCW_total, sizeof(char*));
    for (i = 0; i < NCW_total; i++) temp_message[i] = (char*)calloc(N - rank, sizeof(char));

    int** dec_bit = (int**)calloc(index_N, sizeof(int*));
    for (i = 0; i < index_N; i++) dec_bit[i] = (int*)calloc(num_oligo, sizeof(int));
    char** dec_seq = (char**)calloc(n_pos, sizeof(char*));
    for (i = 0; i < n_pos; i++) {
        dec_seq[i] = (char*)calloc(num_oligo, sizeof(char));
        memset(dec_seq[i], 'N', num_oligo);
    }

    index_temp = (int*)calloc(index_N, sizeof(int));
    index_punc = (int*)calloc(n_puncturing, sizeof(int));
    std::vector<double> reliabilities(num_oligo, 0.0);

    char *dummy, *line_buf;
    line_buf = (char*)calloc(N - rank, sizeof(char));
    FILE *fp       = fopen(pcfg.message_path.c_str(), "r");
    if (!fp) { printf("Can't open file: %s\n", pcfg.message_path.c_str()); exit(0); }
    for (i = 0; i < NCW_total; i++) {
        dummy = fgets(line_buf, N - rank, fp);
        if (!dummy) break;
        for (j = n_shortening; j < N - rank; j++) temp_message[i][j] = dummy[j-n_shortening];
        n_msg_lines++;
    }
    fclose(fp);
    if (n_msg_lines < NCW) {
        printf("Message file has %d frames, need at least %d\n", n_msg_lines, NCW);
        exit(0);
    }
    if (r2_on && n_msg_lines < NCW_total)
        printf("[R2] Warning: message file has %d of %d frames; positions without ground truth "
               "are not decoded in R2\n", n_msg_lines, NCW_total);

    FILE *idx_fp   = fopen(pcfg.index_path.c_str(), "r");
    if (!idx_fp) { printf("Can't open file: index\n"); exit(0); }
    unsigned int idx_chk = 0;
    for (i = 0; i < N - n_shortening; i++) {
        idx_chk = 0;
        for (j = 0; j < index_N; j++) {
            fscanf(idx_fp, "%d", &index_true[i][j]);
            if (j < index_K && index_true[i][j] == 1) idx_chk += (int)pow(2, j);
        }
        index_trueVal[i + n_shortening] = idx_chk;
    }
    fclose(idx_fp);

    FILE *idx_fp2  = fopen(pcfg.index_punc_path.c_str(), "r");
    if (!idx_fp2) { printf("Can't open file: index_puncturing\n"); exit(0); }
    int temp;
    for (i = 0; i < n_puncturing; i++) {
        fscanf(idx_fp2, "%d", &temp);
        index_punc[i] = temp;
        all_index[index_punc[i]] = 2;
    }
    fclose(idx_fp2);

    int temp2 = 0;
    for (i = 0; i < N; i++) {
        if (i < n_shortening) { all_index[i] = -1; index_trueVal[i] = -1; }
        else if (all_index[i] != 2) {
            for (k = 0; k < index_N; k++) {
                dec_bit[k][temp2] = index_true[i-n_shortening][k];
                if (k % 2 == 1) {
                    int b0 = dec_bit[k-1][temp2], b1 = dec_bit[k][temp2];
                    if (!b0 && !b1) dec_seq[k/2][temp2] = 'A';
                    else if (!b0 && b1) dec_seq[k/2][temp2] = 'C';
                    else if (b0 && !b1) dec_seq[k/2][temp2] = 'G';
                    else dec_seq[k/2][temp2] = 'T';
                }
            }
            save_idx[i] = temp2; temp2++;
        }
    }
    for (i = n_shortening; i < N; ++i) {
        if (all_index[i] != 2) {
            int ol = save_idx[i];
            if (ol >= 0 && ol < num_oligo) inv_save_idx[ol] = i;
        }
    }

    int total_clusters = 0;
    for (auto& tc : tiles) total_clusters += tc.n;

    char msg[256];
    sprintf(msg, "Total clusters across %d tiles: %d", (int)tiles.size(), total_clusters);
    logger->info(msg);

    int rsn = sampledNum;
    std::mt19937 rng(rand_seed);
    std::cout << rand_seed << "\n";
    if (rsn <= 0 || rsn > total_clusters) rsn = total_clusters;

    std::vector<int> all_global(total_clusters);
    std::iota(all_global.begin(), all_global.end(), 0);
    for (int i = (int)all_global.size() - 1; i > 0; i--) {
        int j = rng() % (i + 1);
        std::swap(all_global[i], all_global[j]);
    }
    all_global.resize(rsn);
    all_global.shrink_to_fit();

    std::vector<origin> origins(rsn);
    std::vector<int> sorted_sample = all_global;
    std::sort(sorted_sample.begin(), sorted_sample.end());

    for (int i = 0; i < rsn; i++) {
        int g = all_global[i];
        for (int t = 0; t < (int)tiles.size(); t++) {
            if (g >= tiles[t].off && g < tiles[t].off + tiles[t].n) {
                origins[i].tile_idx = t;
                origins[i].intra_tile_idx = g - tiles[t].off;
                break;
            }
        }
    }

    std::vector<std::vector<samp>> sampled_per_tile(tiles.size());
    for (int i = 0; i < rsn; i++) {
        sampled_per_tile[origins[i].tile_idx].push_back({i, origins[i].intra_tile_idx});
    }

    std::vector<std::vector<int>> tile_local_ids(tiles.size());
    for (int t = 0; t < (int)tiles.size(); t++) {
        for (auto& sr : sampled_per_tile[t]) tile_local_ids[t].push_back(sr.local_idx);
    }

    fprintf(stderr, "Sampled %d reads from %d total across %d tiles\n",
            rsn, total_clusters, (int)tiles.size());
    for (int t = 0; t < (int)tiles.size(); t++) {
        fprintf(stderr, "  Tile %d_%04d: %d sampled\n",
                tiles[t].lane, tiles[t].id, (int)sampled_per_tile[t].size());
    }

    auto L2G = [&](int local) -> int { return all_global[local]; };

    int nobj = rsn;
    const size_t rowBytes = sizeof(float) * ncol;

    const int j0 = index_N / 2;

    std::vector<float*> y(n_cif_total, nullptr);
    std::vector<float*> yc(n_cif_total, nullptr);
    std::vector<float*> e(n_cif_total, nullptr);

    float* e0 = new float[(size_t)nobj * ncol]();
    auto new_e  = [&](size_t) -> float* { return e0; };
    auto free_e = [&](float*& p) { p = nullptr; };
    std::vector<float*> qs(n_cif_total, nullptr);
    std::vector<float*> xs(n_cif_total, nullptr);
    unsigned char* sequence = new unsigned char[nobj * ncycles];

    std::vector<int> slot_of(nobj);
    std::iota(slot_of.begin(), slot_of.end(), 0);
    int  n_slots = nobj;
    long n_bc_last = 0;
    long n_compactions = 0;
    auto slot_elems = [&]() { return (size_t)n_slots * ncol; };

    std::vector<std::vector<bool>> cpt;

    std::vector<std::vector<int>> valid_cl(num_oligo);
    std::vector<std::vector<int>> valid_cl_global(num_oligo);

    struct eject { int local_id, global_id, from_oligo, ejected_cycle; };
    std::vector<eject> out_cluster;
    std::vector<int> N_read, invalid_read;
    std::vector<std::vector<int>> clustered(nobj);

    std::vector<std::vector<char>> fix_sequences(nobj);

    constexpr bool kKeepOrgSeq = false;
    std::vector<std::vector<char>> org_sequences(kKeepOrgSeq ? nobj : 0);

    std::vector<uint8_t> decoded_ok(n_pos, 0);
    const int index_half = index_N / 2;
    for (int c = 0; c < index_half; ++c) decoded_ok[c] = 1;
    bool has_failed_cycles = false;
    bool first_clustering_done = false;
    int failure_triggered_clustering_done = 0;

    int failed_cycle_count = 0;
    bool first_failure_occurred = false;

    std::vector<int> phase_offset(nobj, 0);
    std::vector<uint8_t> retired(nobj, 0);
    cstats classification_stats;
    std::vector<itrack> trackers(nobj);


    const std::string run_tag = savesuffix + "_RSN" + std::to_string(sampledNum)
                              + "_seed" + std::to_string(rand_seed);

    const bool rel_on = flags.use_track_reliability_llr;
    std::vector<float> w_read(nobj, 1.0f);
    std::vector<float> w_cal(nobj, 1.0f);
    std::vector<long> rel_last_mis(rel_on ? nobj : 0, REL_NEVER);
    long rel_step = 0;
    if (rel_on) g_rel_last_mis = &rel_last_mis;
    bool rel_ready = false;
    auto base_bits = [](char b, int& b1, int& b2) -> bool {
        switch (b) {
            case 'A': b1 = 0; b2 = 0; return true;
            case 'C': b1 = 0; b2 = 1; return true;
            case 'G': b1 = 1; b2 = 0; return true;
            case 'T': b1 = 1; b2 = 1; return true;
            default:  return false;
        }
    };

    auto rel_reset = [&]() {
        rel_ready = false;
        std::fill(w_cal.begin(), w_cal.end(), 1.0f);
    };

    auto rel_observe = [&](const std::function<char(int)>& obs_of, const std::function<char(int)>& ref) {
        rel_step++;
        rel_ready = true;
        for (int ol = 0; ol < num_oligo; ++ol) {
            if (valid_cl[ol].empty()) continue;
            int rb1, rb2;
            if (!base_bits(ref(ol), rb1, rb2)) continue;
            for (int lid : valid_cl[ol]) {
                if (retired[lid]) continue;
                int ob1, ob2;
                if (!base_bits(obs_of(lid), ob1, ob2)) continue;
                if ((ob1 != rb1) || (ob2 != rb2)) rel_last_mis[lid] = rel_step;
            }
        }
    };

    std::vector<char> rel_tent(num_oligo, 'N');
    auto rel_build_tentative = [&](const double* l1, const double* l2) {
        long n_ok = 0;
        int dec_cnt = 0;
        for (int jj = n_shortening; jj < N; jj++) {
            if (all_index[jj] != 0) continue;
            const int b1 = bit_stream_trans1[jj], b2 = bit_stream_trans2[jj];
            char b = (!b1 && !b2) ? 'A' : (!b1 && b2) ? 'C' : (b1 && !b2) ? 'G' : 'T';
            if (l1[jj] == 0.0 || l2[jj] == 0.0) b = 'N';
            if (dec_cnt < num_oligo) { rel_tent[dec_cnt] = b; if (b != 'N') n_ok++; }
            dec_cnt++;
        }
        return n_ok;
    };
    double wc_mean = 1, wc_min = 1, wc_max = 1;
    auto rel_refresh = [&]() {
        if (!rel_on) return;
        for (int lid = 0; lid < nobj; ++lid) {
            const bool clean = (rel_step - rel_last_mis[lid]) > pcfg.rel_clean_window;
            w_cal[lid] = (rel_ready && clean) ? (float)pcfg.rel_clean_scale : 1.0f;
        }
        long n_cl = 0; double s_wc = 0;
        double mn = 1e30, mx = -1e30;
        for (const auto& cl : valid_cl)
            for (int lid : cl) {
                if (retired[lid]) continue;
                n_cl++; s_wc += w_cal[lid];
                mn = std::min(mn, (double)w_cal[lid]); mx = std::max(mx, (double)w_cal[lid]);
            }
        if (n_cl > 0) { wc_mean = s_wc / n_cl; wc_min = mn; wc_max = mx; }
    };

    long n_cal_tries = 0, n_cal_frames_ok = 0;
    auto cal_available = [&]() -> bool {
        return rel_on && rel_ready;
    };

    auto pending_tracker = [&](int lid) -> bool {
        if (!flags.use_indel_correction || !trackers[lid].active || !trackers[lid].aligner) return false;
        const rflag f = trackers[lid].aligner->rt_flag;
        if (f == rflag::TRACK_DEL || f == rflag::TRACK_INS) return true;
        return trackers[lid].suspicious && (f == rflag::TRACK || f == rflag::TEMP);
    };

    auto build_llr_w = [&](const std::function<char(int)>& obs_of,
                           const std::vector<float>& w, std::vector<double>& out1, std::vector<double>& out2) {
        out1.assign(N, 0.0); out2.assign(N, 0.0);
        for (int ii = 0; ii < n_shortening; ii++) { out1[ii] = 30.0; out2[ii] = 30.0; }
        for (int ii = n_shortening; ii < N; ii++) {
            if (all_index[ii] == 2) continue;
            const int ol = save_idx[ii];
            if (valid_cl[ol].empty()) continue;
            int acs = 0;
            for (int lid : valid_cl[ol]) if (!retired[lid]) acs++;
            const bool isc = (acs <= pcfg.small_cluster_size);
            double z1 = 0, o1 = 0, z2 = 0, o2 = 0, z1f = 0, o1f = 0, z2f = 0, o2f = 0;
            for (int lid : valid_cl[ol]) {
                if (retired[lid] || pending_tracker(lid)) continue;
                const double wl = w[lid];
                const char ob = obs_of(lid);
                count_base_w(ob, wl, z1, o1, z2, o2);
                if (!(isc && trackers[lid].active)) count_base_w(ob, wl, z1f, o1f, z2f, o2f);
            }
            const double a1 = (z1 - o1) * err_log, a2 = (z2 - o2) * err_log;
            const double f1 = (z1f - o1f) * err_log, f2 = (z2f - o2f) * err_log;
            out1[ii] = (a1 * f1 < 0) ? f1 : (fabs(f1) > fabs(a1) ? f1 : a1);
            out2[ii] = (a2 * f2 < 0) ? f2 : (fabs(f2) > fabs(a2) ? f2 : a2);
        }
    };

    auto decode_failed_frames = [&](const std::vector<double>& l1, const std::vector<double>& l2,
                                    char* m1, char* m2, long& e1, long& e2, long& t1, long& t2) {
        char* rt = (char*)calloc(N, sizeof(char));
        std::vector<double> c;
        if (e1 > 0) {
            c = l1; long r = 0, t = 0; n_cal_tries++;
            iter[ldpc_decode(H, c.data(), rt, chks, &r, &t, iter_bit, iter_frame, iter_check, m1, rank, n_shortening, MaxIteration)]++;
            if (r == 0) { memcpy(bit_stream_trans1, rt, N); e1 = 0; t1 = t; n_cal_frames_ok++; }
        }
        if (e2 > 0) {
            c = l2; long r = 0, t = 0; n_cal_tries++;
            iter[ldpc_decode(H, c.data(), rt, chks, &r, &t, iter_bit, iter_frame, iter_check, m2, rank, n_shortening, MaxIteration)]++;
            if (r == 0) { memcpy(bit_stream_trans2, rt, N); e2 = 0; t2 = t; n_cal_frames_ok++; }
        }
        free(rt);
    };
    auto w_cal_desc = [&]() {
        char b[96];
        snprintf(b, sizeof(b), "w_cal x%.2f, mean=%.2f [%.2f, %.2f]",
                 rel_ready ? pcfg.rel_clean_scale : 1.0, wc_mean, wc_min, wc_max);
        return std::string(b);
    };

    struct timers {
        double basecall = 0, index_cluster = 0, tracking = 0, llr_block = 0, ldpc = 0,
               reliability = 0, pruning = 0, recluster_block = 0, retro = 0;
    } T;
    std::vector<uint8_t> frame_ok(NCW, 0);
    int  frames_ok_cnt       = 0;
    int  first_frame_cycle   = -1;  double first_frame_wall = -1;
    int  full_recovery_cycle = -1;  double full_recovery_wall = -1;
    long frame_err_first_pass = 0;
    long n_retired_chastity = 0, n_pruned = 0, n_reclustered = 0;
    int  n_crc_valid_reads = 0, n_invalid_initial = 0;
    auto update_frame_milestones = [&](int cyc) {
        frames_ok_cnt = 0;
        for (uint8_t f : frame_ok) frames_ok_cnt += f;
        if (first_frame_cycle < 0 && frames_ok_cnt > 0) {
            first_frame_cycle = cyc; first_frame_wall = wall_since(g_wall_start);
        }
        if (full_recovery_cycle < 0 && frames_ok_cnt == NCW) {
            full_recovery_cycle = cyc; full_recovery_wall = wall_since(g_wall_start);
        }
    };


    int** bitSequences = (int**)calloc(nobj, sizeof(int*));
    for (i = 0; i < nobj; i++) bitSequences[i] = (int*)calloc(index_N, sizeof(int));

    std::vector<int> selected;
    selected.reserve(nobj);
    std::vector<char> mark(nobj, 0);

    int nframe = 0;
    bool use_filtered_llr = false;
    double *received_LR1_filtered = (double*)calloc(N, sizeof(double));
    double *received_LR2_filtered = (double*)calloc(N, sizeof(double));

    std::vector<double> llr1_orig_log(N, 0.0), llr2_orig_log(N, 0.0);

    std::vector<double> llr1_sel_log(N, 0.0),  llr2_sel_log(N, 0.0);



    auto load_cycle_raw = [&](int c) {
        if (y[c] != nullptr) return;

        y[c] = new float[slot_elems()]();
        e[c] = new_e(slot_elems());

        for (int t = 0; t < (int)tiles.size(); t++) {
            uint32_t tile_nc = 0; int err = 0;
            float* tile_data = read_cif(
                tiles[t].root.c_str(), tiles[t].lane, tiles[t].id,
                c + 1, &tile_nc, &err);
            if (!tile_data || err) {
                fprintf(stderr, "Error reading CIF tile %d_%04d cycle %d\n",
                        tiles[t].lane, tiles[t].id, c+1);
                if (tile_data) delete[] tile_data;
                continue;
            }

            for (auto& sr : sampled_per_tile[t]) {
                const int sl = slot_of[sr.local_idx];
                if (sl < 0) continue;
                memcpy(&y[c][(size_t)sl * ncol],
                       &tile_data[(size_t)sr.intra_tile_idx * ncol], rowBytes);
            }

            delete[] tile_data;
        }
    };

    auto free_cycle = [&](int c) {
        if (c < 0 || c >= ncycles) return;
        if (y[c]) { delete[] y[c]; y[c] = nullptr; }
        if (yc[c]) { delete[] yc[c]; yc[c] = nullptr; }
        free_e(e[c]);
    };

    int wmax = 0;
    std::vector<int> tws;
    std::function<void(int, const std::vector<int>&, int)> bcall;

    bool needs_estimation = false;
    for (auto& tc : tiles) {
        bool need_matrix  = flags.use_matrix_correction  && !tc.mf;
        bool need_phasing = flags.use_phasing_correction && !tc.pf;
        if (need_matrix || need_phasing) { needs_estimation = true; break; }
    }

    sprintf(msg, "Loading %d index cycles...", j0);
    logger->info(msg);
    for (int c = 0; c < j0; c++) {
        load_cycle_raw(c);
        fprintf(stderr, "  Loaded cycle %d raw intensity\n", c+1);
    }

    if (needs_estimation) {
        sprintf(msg, "Estimating matrix/phasing from %d cycles using ALL tile clusters...", j0);
        logger->info(msg);

        for (int t = 0; t < (int)tiles.size(); t++) {
            bool do_matrix  = flags.use_matrix_correction  && !tiles[t].mf;
            bool do_phasing = flags.use_phasing_correction && !tiles[t].pf;
            if (!do_matrix && !do_phasing) continue;

            int num_tile_clusters = tiles[t].n;
            if (num_tile_clusters < 500) {
                sprintf(msg, "Tile %d_%04d: only %d clusters, skipping estimation (min=500)",
                        tiles[t].lane, tiles[t].id, num_tile_clusters);
                logger->info(msg);
            } else {
                sprintf(msg, "Tile %d_%04d: estimating from %d clusters (matrix=%s, phasing=%s)...",
                        tiles[t].lane, tiles[t].id, num_tile_clusters,
                        do_matrix  ? "YES" : "SKIP",
                        do_phasing ? "YES" : "SKIP");
                logger->info(msg);

                std::vector<std::vector<float>> ye(j0);
                for (int c = 0; c < j0; c++) {
                    ye[c].assign((size_t)num_tile_clusters * ncol, 0.0f);
                    uint32_t tile_nc = 0; int err = 0;
                    float* tile_data = read_cif(
                        tiles[t].root.c_str(), tiles[t].lane, tiles[t].id,
                        c + 1, &tile_nc, &err);
                    if (!tile_data || err) {
                        fprintf(stderr, "Error reading CIF tile %d_%04d cycle %d (estimation)\n",
                                tiles[t].lane, tiles[t].id, c+1);
                        if (tile_data) delete[] tile_data;
                        continue;
                    }
                    memcpy(ye[c].data(), tile_data,
                           (size_t)num_tile_clusters * ncol * sizeof(float));
                    delete[] tile_data;
                }

                if (do_matrix)  est_m (tiles[t], ye, num_tile_clusters, ncol, j0-1, logger);
                if (do_phasing) est_pq(tiles[t], ye, num_tile_clusters, ncol, j0, logger);
            }

            if (!do_matrix && !tiles[t].mf) {
                tiles[t].me = new float[ncol * ncol];
                for (int r = 0; r < ncol; r++)
                    for (int c = 0; c < ncol; c++)
                        tiles[t].me[r*ncol+c] = (r == c) ? 1.0f : 0.0f;
                tiles[t].m = new xmat();
                tiles[t].m->set(tiles[t].me, ncol);
            }
            if (!do_phasing && !tiles[t].pf) {
                tiles[t].pq.p    = 0.0;
                tiles[t].pq.q = 0.0;
            }
        }
    } else {
        for (auto& tc : tiles) {
            if (!flags.use_matrix_correction && !tc.mf) {
                tc.me = new float[ncol * ncol];
                for (int r = 0; r < ncol; r++)
                    for (int c = 0; c < ncol; c++)
                        tc.me[r*ncol+c] = (r == c) ? 1.0f : 0.0f;
                tc.m = new xmat();
                tc.m->set(tc.me, ncol);
            }
            if (!flags.use_phasing_correction && !tc.pf) {
                tc.pq.p    = 0.0;
                tc.pq.q = 0.0;
            }
        }
        sprintf(msg, "Skipping estimation (matrix=%s, phasing=%s)",
                flags.use_matrix_correction  ? "ON" : "OFF",
                flags.use_phasing_correction ? "ON" : "OFF");
        logger->info(msg);
    }

    malloc_trim(0);

    init2(tiles, ncycles, ncol, logger, flags);

    tws.resize(tiles.size());
    for (int t = 0; t < (int)tiles.size(); t++) {
        tws[t] = tiles[t].ws;
        if (tws[t] > wmax) wmax = tws[t];
    }
    sprintf(msg, "Max window size across tiles: %d", wmax);
    logger->info(msg);
    cpt.assign(tiles.size(), std::vector<bool>(ncycles, false));

    for (int c = 0; c < j0; c++) {
        if (y[c] && !yc[c]) {
            yc[c] = new float[slot_elems()]();
        }
    }

    std::vector<uint8_t> bc_flag(nobj, 0);
    auto tile_slots = [&](int t, const std::vector<int>& list) {
        std::vector<int> out;
        for (int lid : list) bc_flag[lid] = 1;
        for (auto& sr : sampled_per_tile[t]) {
            const int lid = sr.local_idx;
            if (retired[lid] || slot_of[lid] < 0) continue;
            if (!bc_flag[lid]) continue;
            out.push_back(slot_of[lid]);
        }
        for (int lid : list) bc_flag[lid] = 0;
        return out;
    };

    auto compact_slots = [&](const std::vector<int>& keep, seg* sg, const char* where) {
        std::vector<uint8_t> k(nobj, 0);
        int n_keep = 0;
        for (int lid : keep) if (!retired[lid] && slot_of[lid] >= 0 && !k[lid]) { k[lid] = 1; n_keep++; }
        const int n_drop = n_slots - n_keep;
        if (n_drop <= 0 || n_drop < 0.02 * n_slots) return;
        const auto t0 = sclock::now();
        std::vector<int> new_slot(nobj, -1);
        std::vector<int> src;
        src.reserve(n_keep);
        for (int lid = 0; lid < nobj; ++lid)
            if (k[lid]) { new_slot[lid] = (int)src.size(); src.push_back(slot_of[lid]); }
        const int ns = (int)src.size();
        auto remap = [&](std::vector<float*>& V) {
            for (auto& a : V) {
                if (!a) continue;
                float* b = new float[(size_t)ns * ncol];
                for (int s2 = 0; s2 < ns; ++s2)
                    memcpy(&b[(size_t)s2 * ncol], &a[(size_t)src[s2] * ncol], rowBytes);
                delete[] a; a = b;
            }
        };
        remap(y); remap(yc);
        remap(xs); remap(qs);
        if (sequence) { delete[] sequence; sequence = new unsigned char[(size_t)ncycles * ns](); }
        if (sg && sg->seq) { delete[] sg->seq; sg->seq = new unsigned char[(size_t)sg->len * ns](); }
        long n_freed = 0;
        for (int lid = 0; lid < nobj; ++lid) {
            if (slot_of[lid] >= 0 && new_slot[lid] < 0) {
                std::vector<char>().swap(fix_sequences[lid]);
                if (trackers[lid].active) trackers[lid].cleanup();
                n_freed++;
            }
        }
        const int old = n_slots;
        slot_of.swap(new_slot);
        n_slots = ns;
        n_compactions++;
        sprintf(msg, "[MEM] CIF compaction (%s): slots %d -> %d (dropped %ld reads), %.2f s",
                where, old, ns, n_freed, wall_since(t0));
        logger->info(msg);
    };

    bcall = [&](int cycle, const std::vector<int>& active_reads_list, int num_active) {
        for (int t = 0; t < (int)tiles.size(); t++) {
            int ws = tws[t];
            int first = std::max(0, cycle - ws/2);
            int last = std::min(ncycles - 1, first + ws - 1);
            for (int c = first; c <= last; c++) {
                load_cycle_raw(c);
                if (!yc[c]) yc[c] = new float[slot_elems()]();
            }
        }

        n_bc_last = 0;
        qs[cycle] = new float[slot_elems()]();
        xs[cycle] = new float[slot_elems()]();

        for (int t = 0; t < (int)tiles.size(); t++) {
            if (sampled_per_tile[t].empty()) continue;
            int ws = tws[t];
            int firstData = std::max(0, cycle - ws/2);
            int numData = std::min(ws, ncycles - firstData);

            std::vector<int> tile_active = tile_slots(t, active_reads_list);
            n_bc_last += (long)tile_active.size();
            if (tile_active.empty()) continue;

            for (int c = firstData; c < firstData + numData; c++) {
                if (flags.use_matrix_correction && !cpt[t][c]) {
                    tiles[t].bc->xtalk(
                        &y[firstData], *tiles[t].mi,
                        &yc[firstData], tile_active.data(),
                        (int)tile_active.size(), ncol, c - firstData, firstData);
                    cpt[t][c] = true;
                }
            }

            float** input_signal = flags.use_matrix_correction
                                ? &yc[firstData]
                                : &y[firstData];

            tiles[t].bc->call(
                input_signal, &e[firstData],
                *tiles[t].mi, tile_active.data(),
                (int)tile_active.size(), n_slots, ncol, cycle,
                sequence, qs[cycle], xs[cycle],
                numData, firstData);
        }

        if (qs[cycle]) { delete[] qs[cycle]; qs[cycle] = nullptr; }
        if (cycle >= index_half && xs[cycle]) {
            delete[] xs[cycle]; xs[cycle] = nullptr;
        }

        int finished = cycle - wmax / 2;
        if (finished >= 0) {
            free_cycle(finished);
            for (int t = 0; t < (int)tiles.size(); t++) cpt[t][finished] = false;
        }
    };

    sprintf(msg, "Basecalling %d index cycles with estimated params...", j0);
    logger->info(msg);
    std::vector<int> all_reads(nobj);
    std::iota(all_reads.begin(), all_reads.end(), 0);

    sprintf(msg, "Starting basecalling for %d cycles, %d reads...", ncycles, nobj);
    logger->info(msg);

    int cycle;
    for (cycle = 0; cycle < ncycles; cycle++) {
        clock_t decoding_start = clock();

        if (cycle <= index_half - 1) {
            fprintf(stderr, "cycle: %d\n", cycle + 1);
            { auto t0 = sclock::now();
              bcall(cycle, all_reads, nobj);
              T.basecall += wall_since(t0); }

            if (cycle == index_half - 1) {
                if (flags.use_chastity_filter) {
                    const float  CHASTITY   = 0.6f;
                    const int    PURE_BASES = std::min(pcfg.chastity_pure_bases, index_half);
                    const int    MAX_FAIL   = 1;

                    int n_chastity_retired = 0;

                    for (int li = 0; li < nobj; li++) {
                        if (retired[li]) continue;

                        int  fail_count    = 0;
                        bool should_retire = false;

                        for (int c = 0; c < PURE_BASES; c++) {
                            if (!xs[c]) continue;

                            const float* sig = xs[c] + li * ncol;

                            float max1 = 1.f, max2 = 1.f;
                            int   imax1 = -1;

                            for (int ch = 0; ch < ncol; ch++) {
                                if (sig[ch] > max1) { max1 = sig[ch]; imax1 = ch; }
                            }
                            for (int ch = 0; ch < ncol; ch++) {
                                if (ch != imax1 && sig[ch] > max2) { max2 = sig[ch]; }
                            }

                            if (imax1 == -1) {
                                fail_count = MAX_FAIL + 1;
                                should_retire = true;
                                break;
                            }

                            float purity = max1 / (max1 + max2);
                            if (purity < CHASTITY) {
                                ++fail_count;
                                if (fail_count > MAX_FAIL) {
                                    should_retire = true;
                                    break;
                                }
                            }
                        }

                        if (should_retire) {
                            retired[li] = 1;
                            ++n_chastity_retired;
                        }
                    }

                    if (flags.use_chastity_filter) n_retired_chastity = n_chastity_retired;
                    sprintf(msg,
                            "Chastity %s (pure_bases=%d, threshold=%.2f, max_fail=%d): "
                            "%d / %d reads %s",
                            flags.use_chastity_filter ? "filter" : "check (filter off)",
                            PURE_BASES, CHASTITY, MAX_FAIL, n_chastity_retired, nobj,
                            flags.use_chastity_filter ? "retired" : "flagged NPF");
                    logger->info(msg);
                }

                auto t_idx0 = sclock::now();
                index_clustering(&sequence[0], nobj, index_half, clustered, 1);
                seq2bit(&sequence[0], bitSequences, nobj, index_half);

                int crc_result = 0, cnt = 0;
                int cnt_valid = 0, cnt_valid_read = 0;
                int cnt_undet = 0, cnt_undet_read = 0;
                int cnt_fail = 0, cnt_fail_read = 0;
                int cnt_N = 0, cnt_N_read = 0;
                int find_idx;

                for (i = 0; i < nobj; i++) {
                    idx_chk = -1;
                    if (clustered[i].size() > 0) {
                        idx_chk = 0; cnt++;
                        bool has_minus_one = false;
                        for (j = 0; j < index_N; j++) {
                            index_temp[j] = bitSequences[i][j];
                            if (index_temp[j] == -1) has_minus_one = true;
                            if (j < index_K && index_temp[j] == 1) idx_chk += (int)pow(2, j);
                        }
                        if (has_minus_one) {
                            cnt_N++;
                            for (k = 0; k < (int)clustered[i].size(); k++) {
                                if (!retired[clustered[i][k]])
                                    N_read.push_back(clustered[i][k]);
                                cnt_N_read++;
                            }
                            continue;
                        }
                        crc_result = crc_check(index_temp, index_K, n_index_crc);
                        if (crc_result == 0) {
                            find_idx = bsearch_i(index_trueVal, N, idx_chk);
                            if (find_idx != -1) {
                                if (all_index[find_idx] != 2) {
                                    cnt_valid++;
                                    for (k = 0; k < (int)clustered[i].size(); k++) {
                                        int local_id = clustered[i][k];

                                        if (retired[local_id]) continue;
                                        int global_id = L2G(local_id);
                                        valid_cl[save_idx[find_idx]].push_back(local_id);
                                        valid_cl_global[save_idx[find_idx]].push_back(global_id);
                                        cnt_valid_read++;
                                    }
                                }
                            } else {
                                cnt_undet++;
                                for (k = 0; k < (int)clustered[i].size(); k++) {
                                    if (!retired[clustered[i][k]])
                                        invalid_read.push_back(clustered[i][k]);
                                    cnt_undet_read++;
                                }
                            }
                        } else {
                            cnt_fail++;
                            for (k = 0; k < (int)clustered[i].size(); k++) {
                                if (!retired[clustered[i][k]])
                                    invalid_read.push_back(clustered[i][k]);
                                cnt_fail_read++;
                            }
                        }
                    }
                }

                for (i = 0; i < nobj; i++) {
                    if (retired[i]) continue;
                    fix_sequences[i].reserve(ncycles + 8);
                    if (kKeepOrgSeq) org_sequences[i].reserve(ncycles);
                    for (j = 0; j < index_half; j++) {
                        fix_sequences[i].push_back(sequence[nobj * j + i]);
                        if (kKeepOrgSeq) org_sequences[i].push_back(sequence[nobj * j + i]);
                    }
                }

                for (const auto& lst : valid_cl) {
                    for (int id : lst) { if (!mark[id]) { mark[id] = 1; selected.push_back(id); } }
                }
                for (auto& v : valid_cl) {
                    std::sort(v.begin(), v.end());
                    v.erase(std::unique(v.begin(), v.end()), v.end());
                }

                for (int ii = 0; ii < nobj; ii++) free(bitSequences[ii]);
                free(bitSequences); bitSequences = nullptr;
                std::vector<std::vector<int>>().swap(clustered);
                for (int c = 0; c < index_half; c++) {
                    if (xs[c]) { delete[] xs[c]; xs[c] = nullptr; }
                }

                n_crc_valid_reads = cnt_valid_read;
                n_invalid_initial = (int)invalid_read.size();
                T.index_cluster += wall_since(t_idx0);
                sprintf(msg, "CRC check: valid=%d(%d reads), fail=%d, N=%d, undet=%d",
                        cnt_valid, cnt_valid_read, cnt_fail, cnt_N, cnt_undet);
                logger->info(msg);
            }
        }
        else {
            nframe += 2;

            std::vector<int> active_union;
            active_union.reserve(selected.size() + invalid_read.size());
            for (int id : selected) { if (!retired[id]) active_union.push_back(id); }
            for (int id : invalid_read) { if (!retired[id]) active_union.push_back(id); }
            std::sort(active_union.begin(), active_union.end());
            active_union.erase(std::unique(active_union.begin(), active_union.end()), active_union.end());

            int selected_cl = (int)active_union.size();
            { auto t_cp0 = sclock::now();
              compact_slots(active_union, nullptr, "R1");
              T.basecall += wall_since(t_cp0); }

            if (selected_cl > 0) {
                auto t_bc0 = sclock::now();
                bcall(cycle, active_union, selected_cl);
                T.basecall += wall_since(t_bc0);

                for (int id : active_union) {
                    char b = sequence[(size_t)cycle * n_slots + slot_of[id]];
                    fix_sequences[id].push_back(b);
                    if (kKeepOrgSeq) org_sequences[id].push_back(b);
                }
            }

            auto t_llr0 = sclock::now();

            const bool cal_first = pcfg.rel_cal_in_filtered && rel_on &&
                                   use_filtered_llr && cal_available();
            const std::vector<float>& w_llr = cal_first ? w_cal : w_read;
            for (i = 0; i < n_shortening; i++) {
                received_LR1[i] = 30.0; received_LR2[i] = 30.0;
                if (use_filtered_llr) { received_LR1_filtered[i] = 30.0; received_LR2_filtered[i] = 30.0; }
            }
            for (i = n_shortening; i < N; i++) {
                temp_zero1 = temp_one1 = temp_zero2 = temp_one2 = 0;
                double temp_zero1_f = 0, temp_one1_f = 0, temp_zero2_f = 0, temp_one2_f = 0;

                if (all_index[i] == 2) {
                    received_LR1[i] = 0.0; received_LR2[i] = 0.0;
                    if (use_filtered_llr) { received_LR1_filtered[i] = 0.0; received_LR2_filtered[i] = 0.0; }
                }
                else if (valid_cl[save_idx[i]].size() > 0) {
                    int ol = save_idx[i];
                    int active_cluster_size = 0;
                    if (use_filtered_llr) {
                        for (int lid : valid_cl[ol]) { if (!retired[lid]) { active_cluster_size++; } }
                    }
                    bool is_small_cluster = (active_cluster_size <= pcfg.small_cluster_size);

                    for (j = 0; j < (int)valid_cl[ol].size(); j++) {
                        const int target_cl = valid_cl[ol][j];
                        if (retired[target_cl]) continue;
                        const int ref_cycle = cycle - 1;

                        char obase = fix_sequences[target_cl][ref_cycle];
                        char dbase = decoded_ok[ref_cycle] ? dec_seq[ref_cycle][ol] : 'N';
                        if (kKeepOrgSeq && decoded_ok[ref_cycle]) org_sequences[target_cl][ref_cycle] = dbase;

                        int indel_ret = 1;
                        if (flags.use_indel_correction) {
                            auto t_tr0 = sclock::now();
                            indel_ret = process_cluster_indel_correction(
                                target_cl, cycle, ref_cycle, ol, dbase, obase,
                                trackers, fix_sequences, phase_offset,
                                retired, classification_stats, L2G, ncycles, dec_seq, decoded_ok, pcfg,
                                valid_cl, selected, mark, invalid_read,
                                flags.use_high_error_retire, cycle, false, false);
                            T.tracking += wall_since(t_tr0);
                        }

                        if (indel_ret == 0) { --j; continue; }
                        if (indel_ret == 2) continue;

                        char obs = fix_sequences[target_cl][cycle];
                        const double wr = w_llr[target_cl];
                        count_base_w(obs, wr, temp_zero1, temp_one1, temp_zero2, temp_one2);

                        if (use_filtered_llr && !(is_small_cluster && trackers[target_cl].active)) {
                            count_base_w(obs, wr, temp_zero1_f, temp_one1_f, temp_zero2_f, temp_one2_f);
                        }
                    }

                                        {
                        int zo1=0, oo1=0, zo2=0, oo2=0;
                        for (int lid : valid_cl[ol]) {
                            if (retired[lid]) continue;
                            int oi = cycle + phase_offset[lid];
                            if (oi < 0 || oi >= (int)fix_sequences[lid].size()) continue;
                            count_base(fix_sequences[lid][oi], zo1, oo1, zo2, oo2);
                        }
                        llr1_orig_log[i] = (zo1 - oo1) * err_log;
                        llr2_orig_log[i] = (zo2 - oo2) * err_log;
                    }
                    received_LR1[i] = (temp_zero1 - temp_one1) * err_log;
                    received_LR2[i] = (temp_zero2 - temp_one2) * err_log;

                    llr1_sel_log[i] = received_LR1[i];
                    llr2_sel_log[i] = received_LR2[i];

                    if (use_filtered_llr) {
                        double f1 = (temp_zero1_f - temp_one1_f) * err_log;
                        double f2 = (temp_zero2_f - temp_one2_f) * err_log;
                        double orig1 = received_LR1[i];
                        double orig2 = received_LR2[i];

                        bool sign_changed1 = (orig1 * f1 < 0);
                        bool sign_changed2 = (orig2 * f2 < 0);

                        received_LR1_filtered[i] = sign_changed1
                                                ? f1
                                                : (fabs(f1) > fabs(orig1) ? f1 : orig1);
                        received_LR2_filtered[i] = sign_changed2
                                                ? f2
                                                : (fabs(f2) > fabs(orig2) ? f2 : orig2);
                    }
                }
                else {
                    received_LR1[i] = 0.0; received_LR2[i] = 0.0;
                    if (use_filtered_llr) { received_LR1_filtered[i] = 0.0; received_LR2_filtered[i] = 0.0; }
                }
            }

            T.llr_block += wall_since(t_llr0);

            auto t_ldpc0 = sclock::now();
            for (j = 0; j < N - rank; j++) {
                message1[j] = temp_message[(cycle - index_half)*2][j];
                message2[j] = temp_message[(cycle - index_half)*2 + 1][j];
            }

            double* llr1 = use_filtered_llr ? received_LR1_filtered : received_LR1;
            double* llr2 = use_filtered_llr ? received_LR2_filtered : received_LR2;

            iter[ldpc_decode(H, llr1, bit_stream_trans1, chks, &bit_err_cnt1, &ber_true1,
                             iter_bit, iter_frame, iter_check, message1, rank, n_shortening, MaxIteration)]++;
            iter[ldpc_decode(H, llr2, bit_stream_trans2, chks, &bit_err_cnt2, &ber_true2,
                             iter_bit, iter_frame, iter_check, message2, rank, n_shortening, MaxIteration)]++;
            T.ldpc += wall_since(t_ldpc0);

            sprintf(msg, "cycle: %d, BER1: %ld, BER2: %ld, unsat1: %ld, unsat2: %ld%s",
                    cycle+1, ber_true1, ber_true2, bit_err_cnt1, bit_err_cnt2,
                    cal_first ? " (filtered, w_cal)" : (use_filtered_llr ? " (filtered)" : ""));
            logger->info(msg);
            {
            int n_selected  = (int)selected.size();
            int n_invalid   = (int)invalid_read.size();
            int n_retired   = 0;
            int n_tracking  = 0;

            for (int i = 0; i < nobj; i++) if (retired[i]) n_retired++;
            for (int i = 0; i < nobj; i++) if (trackers[i].active) n_tracking++;

            int n_active = n_selected + n_invalid;

            sprintf(msg, "[Cycle %d] selected=%d, invalid=%d, active=%d, retired=%d, tracking=%d\n",
                cycle+1, n_selected, n_invalid, n_active, n_retired, n_tracking);
            logger->info(msg);
            }

            if (flags.use_filtered_llr && !use_filtered_llr && (bit_err_cnt1 > 0 || bit_err_cnt2 > 0)) {
                sprintf(msg, "First error at cycle %d - retrying with filtered LLR", cycle+1);
                logger->info(msg);

                for (i = 0; i < n_shortening; i++) { received_LR1_filtered[i] = 30.0; received_LR2_filtered[i] = 30.0; }
                for (i = n_shortening; i < N; i++) {
                    if (all_index[i] == 2) { received_LR1_filtered[i] = 0.0; received_LR2_filtered[i] = 0.0; continue; }
                    if (valid_cl[save_idx[i]].size() == 0) { received_LR1_filtered[i] = 0.0; received_LR2_filtered[i] = 0.0; continue; }
                    int ol = save_idx[i];
                    int acs = 0;
                    for (int lid : valid_cl[ol]) if (!retired[lid]) acs++;
                    bool isc = (acs <= pcfg.small_cluster_size);
                    double z1o=0,o1o=0,z2o=0,o2o=0, z1f=0,o1f=0,z2f=0,o2f=0;
                    for (int lid : valid_cl[ol]) {
                        if (retired[lid]) continue;
                        char obs = fix_sequences[lid][cycle];
                        count_base_w(obs, w_read[lid], z1o, o1o, z2o, o2o);
                        if (!(isc && trackers[lid].active)) count_base_w(obs, w_read[lid], z1f, o1f, z2f, o2f);
                    }
                    double orig1 = (z1o - o1o) * err_log;
                    double orig2 = (z2o - o2o) * err_log;
                    double filt1 = (z1f - o1f) * err_log;
                    double filt2 = (z2f - o2f) * err_log;

                    bool sign_changed1 = (orig1 * filt1 < 0);
                    bool sign_changed2 = (orig2 * filt2 < 0);

                    received_LR1_filtered[i] = sign_changed1
                                            ? filt1
                                            : (fabs(filt1) > fabs(orig1) ? filt1 : orig1);
                    received_LR2_filtered[i] = sign_changed2
                                            ? filt2
                                            : (fabs(filt2) > fabs(orig2) ? filt2 : orig2);
                }

                long r1=0, r2=0, tr1=0, tr2=0;
                auto t_ldpc1 = sclock::now();
                char *rt1=(char*)calloc(N,sizeof(char)), *rt2=(char*)calloc(N,sizeof(char));
                iter[ldpc_decode(H, received_LR1_filtered, rt1, chks, &r1, &tr1, iter_bit, iter_frame, iter_check, message1, rank, n_shortening, MaxIteration)]++;
                iter[ldpc_decode(H, received_LR2_filtered, rt2, chks, &r2, &tr2, iter_bit, iter_frame, iter_check, message2, rank, n_shortening, MaxIteration)]++;
                T.ldpc += wall_since(t_ldpc1);
                sprintf(msg, "Retry: BER1=%ld, BER2=%ld, unsat1=%ld, unsat2=%ld", tr1, tr2, r1, r2);
                logger->info(msg);

                if (r1 == 0 && r2 == 0) {
                    memcpy(bit_stream_trans1, rt1, N); memcpy(bit_stream_trans2, rt2, N);
                    bit_err_cnt1 = r1; bit_err_cnt2 = r2;
                    ber_true1 = tr1; ber_true2 = tr2;
                }
                use_filtered_llr = true;
                free(rt1); free(rt2);
            }

            bool rel_obs_done = false;
            if (rel_on && (bit_err_cnt1 > 0 || bit_err_cnt2 > 0)) {
                if (rel_on) {
                    rel_build_tentative(received_LR1, received_LR2);
                    rel_observe([&](int lid) -> char {
                                    return (cycle < (int)fix_sequences[lid].size()) ? fix_sequences[lid][cycle] : 'N';
                                },
                                [&](int ol) -> char { return rel_tent[ol]; });
                    rel_refresh();
                    rel_obs_done = true;
                }
                if (cal_available()) {
                    auto t_c0 = sclock::now();
                    const long b1 = bit_err_cnt1, b2 = bit_err_cnt2;
                    std::vector<double> c1, c2;
                    build_llr_w([&](int lid) -> char {
                                    return (cycle < (int)fix_sequences[lid].size()) ? fix_sequences[lid][cycle] : 'N';
                                }, cal_first ? w_read : w_cal, c1, c2);
                    decode_failed_frames(c1, c2, message1, message2, bit_err_cnt1, bit_err_cnt2, ber_true1, ber_true2);
                    T.ldpc += wall_since(t_c0);
                    sprintf(msg, "[CAL] cycle %d retry with %s: unsat1 %ld -> %ld, unsat2 %ld -> %ld",
                            cycle + 1, cal_first ? "w_read (first decode used w_cal)" : w_cal_desc().c_str(),
                            b1, bit_err_cnt1, b2, bit_err_cnt2);
                    logger->info(msg);
                }
            }

            const bool ok_fr1 = (bit_err_cnt1 == 0 && ber_true1 == 0);
            const bool ok_fr2 = (bit_err_cnt2 == 0 && ber_true2 == 0);
            int zero_this_cycle = 0;
            if (ok_fr1) zero_this_cycle++;
            if (ok_fr2) zero_this_cycle++;

            zero_ber_stream_cnt += zero_this_cycle;
            {
                const int f1 = (cycle - index_half) * 2;
                if (ok_fr1) frame_ok[f1]     = 1;
                if (ok_fr2) frame_ok[f1 + 1] = 1;
                update_frame_milestones(cycle);
            }

            double elapsed_success = double(clock() - program_start) / CLOCKS_PER_SEC;
            double throughput_sps = (elapsed_success > 0.0)
                                ? (double)zero_ber_stream_cnt / elapsed_success
                                : 0.0;

            if (throughput_file.is_open()) {
                throughput_file << (cycle + 1) << ","
                                << std::fixed << std::setprecision(6) << elapsed_success << ","
                                << zero_ber_stream_cnt << ","
                                << throughput_sps << ","
                                << ber_true1 << ","
                                << ber_true2 << ","
                                << wall_since(g_wall_start) << ","
                                << frames_ok_cnt << "\n";
            }

            if (bit_err_cnt1 == 0 && bit_err_cnt2 == 0) {
                int dec_cnt = 0;
                decoded_ok[cycle] = 1;

                for (j = n_shortening; j < N; j++) {
                    if (all_index[j] == 0) {
                        int b1 = bit_stream_trans1[j], b2 = bit_stream_trans2[j];
                        if (!b1 && !b2) dec_seq[cycle][dec_cnt] = 'A';
                        else if (!b1 && b2) dec_seq[cycle][dec_cnt] = 'C';
                        else if (b1 && !b2) dec_seq[cycle][dec_cnt] = 'G';
                        else dec_seq[cycle][dec_cnt] = 'T';
                        dec_cnt++;
                    }
                }
            } else {
                has_failed_cycles = true;
                failed_cycle_count++;
                first_failure_occurred = true;
            }

            if (rel_on && !rel_obs_done) {
                auto obs_r1 = [&](int lid) -> char {
                    return (cycle < (int)fix_sequences[lid].size()) ? fix_sequences[lid][cycle] : 'N';
                };
                if (decoded_ok[cycle]) {
                    rel_observe(obs_r1, [&](int ol) -> char { return dec_seq[cycle][ol]; });
                } else {
                    rel_build_tentative(received_LR1, received_LR2);
                    rel_observe(obs_r1, [&](int ol) -> char { return rel_tent[ol]; });
                }
                rel_refresh();
            }

            auto compute_reliability = [&]() {
                for (int ol = 0; ol < num_oligo; ++ol) {
                    int cluster_size = 0, total_matches = 0, n_ref_cycles = 0;
                    for (int c = index_half; c <= cycle; ++c)
                        if (decoded_ok[c]) n_ref_cycles++;
                    int n_ref_cycles_effective = 0;
                    for (int lid : valid_cl[ol]) {
                        if (!retired[lid]) {
                            cluster_size++;

                            for (int c = index_half; c <= cycle; ++c) {
                                if (!decoded_ok[c]) continue;
                                if (c >= (int)fix_sequences[lid].size()) continue;

                                char obs = fix_sequences[lid][c];
                                if (obs == '-') continue;

                                if (obs == dec_seq[c][ol]) total_matches++;
                                n_ref_cycles_effective++;
                            }
                        }
                    }

                    int denom = n_ref_cycles_effective;
                    reliabilities[ol] = (denom == 0) ? 0.0 : (double)total_matches / denom;
                }
            };

            { auto t_rel0 = sclock::now();
              compute_reliability();
              T.reliability += wall_since(t_rel0); }

            bit_err += ber_true1 + ber_true2;
            if (!ok_fr1) frame_err++;
            if (!ok_fr2) frame_err++;
            frame_err_first_pass = frame_err;

            bool do_pruning = flags.use_reliability_pruning &&
                (cycle > 19 && (cycle - 19) % pcfg.pruning_period == 0) &&
                cycle < 139;

            std::string clustering_trigger_type = "periodic";
            bool do_clustering = false;
            if (flags.use_edit_clustering) {
                if (cycle == 19) {
                    do_clustering = true;
                    clustering_trigger_type = "periodic";
                } else if (first_clustering_done) {
                    if (!first_failure_occurred) {
                        do_clustering = (cycle > 19 && (cycle - 19) % pcfg.edit_period == 0);
                        clustering_trigger_type = "periodic";
                    } else {
                        do_clustering = (failure_triggered_clustering_done < 2 && failed_cycle_count >= 2);
                        clustering_trigger_type = "failure";
                    }
                }
            }

            auto t_pr0 = sclock::now();
            if (do_pruning) {
                int pruning_count = (cycle - 20) / pcfg.pruning_period;

                static const double prune_thr[5] = {0.99, 0.98, 0.97, 0.96, 0.97};
                const double effective_threshold = prune_thr[std::min(pruning_count, 4)];

                const int TARGET_CLUSTER_SIZE = pcfg.target_cluster_size;
                std::vector<uint8_t> pruned_now(nobj, 0);

                for (int ol = 0; ol < num_oligo; ++ol) {
                    std::vector<int> active_reads;
                    for (int lid : valid_cl[ol]) if (!retired[lid]) active_reads.push_back(lid);
                    int cs = (int)active_reads.size();

                    if (reliabilities[ol] > effective_threshold && cs > TARGET_CLUSTER_SIZE) {
                        int nr = cs - TARGET_CLUSTER_SIZE;
                        std::vector<int> to_remove;
                        for (int lid : active_reads) {
                            if ((int)to_remove.size() >= nr) break;
                            if (trackers[lid].active) to_remove.push_back(lid);
                        }
                        if ((int)to_remove.size() < nr) {
                            std::vector<int> normals;
                            for (int lid : active_reads) if (!trackers[lid].active) normals.push_back(lid);
                            for (int i = (int)normals.size() - 1; i > 0; i--) {
                                int j = rng() % (i + 1);
                                std::swap(normals[i], normals[j]);
                            }
                            for (int lid : normals) { if ((int)to_remove.size() >= nr) break; to_remove.push_back(lid); }
                        }
                        n_pruned += (long)to_remove.size();
                        for (int lid : to_remove) {
                            auto& cl = valid_cl[ol];
                            cl.erase(std::remove(cl.begin(), cl.end(), lid), cl.end());
                            if (mark[lid]) { mark[lid] = 0; pruned_now[lid] = 1; }
                            if (trackers[lid].active) trackers[lid].cleanup();
                        }
                    }
                }

                selected.erase(std::remove_if(selected.begin(), selected.end(),
                                              [&](int l) { return pruned_now[l] != 0; }),
                               selected.end());
            }

            T.pruning += wall_since(t_pr0);

            auto t_rc0 = sclock::now();
            if (do_clustering) {
                if (first_failure_occurred) failure_triggered_clustering_done++;
                first_clustering_done = true;
                failed_cycle_count = 0;

                int seq_start = (cycle == 19) ? 0 : (cycle - pcfg.edit_period + 1);
                std::vector<int> valid_dec_cycles;
                for (int c = seq_start; c <= cycle; c++) {
                    if (decoded_ok[c]) valid_dec_cycles.push_back(c);
                }
                if (valid_dec_cycles.empty()) {
                    for (int c = 0; c < index_half; c++)
                        valid_dec_cycles.push_back(c);
                }
                int seq_len = (int)valid_dec_cycles.size();

                std::vector<int> cl1_oligo;
                for (int ol = 0; ol < num_oligo; ++ol) cl1_oligo.push_back(ol);

                int dec_size = (int)cl1_oligo.size(), rec_size = (int)invalid_read.size();
                if (dec_size > 0 && rec_size > 0) {
                    char** cl1_sub = new char*[dec_size];
                    for (int ii = 0; ii < dec_size; ii++) {
                        cl1_sub[ii] = new char[seq_len + 2];
                        int ol = cl1_oligo[ii];
                        for (int gi = 0; gi < seq_len; gi++) {
                            int c = valid_dec_cycles[gi];
                            cl1_sub[ii][gi] = dec_seq[c][ol];
                        }
                        cl1_sub[ii][seq_len] = '\n'; cl1_sub[ii][seq_len + 1] = '\0';
                    }
                    char** inv_sub = new char*[rec_size];
                    for (int ii = 0; ii < rec_size; ii++) {
                        inv_sub[ii] = new char[seq_len + 2];
                        for (int gi = 0; gi < seq_len; gi++) {
                            int c = valid_dec_cycles[gi];
                            inv_sub[ii][gi] = (c < (int)fix_sequences[invalid_read[ii]].size())
                                            ? acgt_or_filler(fix_sequences[invalid_read[ii]][c]) : 'A';
                        }
                        inv_sub[ii][seq_len] = '\n'; inv_sub[ii][seq_len + 1] = '\0';
                    }

                    sprintf(msg,
                        "Edit-clustering at cycle %d: valid_dec_cycles=%d, dec=%d, inv=%d\n",
                            cycle+1, seq_len, dec_size, rec_size);
                    logger->info(msg);

                    std::vector<std::vector<int>> dc; std::vector<int> uv;
                    int edit_threshold = (cycle == 19) ? 1 : pcfg.edit_dist_threshold;

                    if(cycle == 19)
                        tailored_clustering(edit_threshold, 1, cl1_sub, inv_sub, dec_size, rec_size, dc, uv, 0, 0, 0, seq_len);
                    else
                        tailored_clustering(edit_threshold, 1, cl1_sub, inv_sub, dec_size, rec_size, dc, uv, edit_threshold, 0, 0, seq_len);

                    for (int ii = 0; ii < dec_size; ii++) delete[] cl1_sub[ii]; delete[] cl1_sub;
                    for (int ii = 0; ii < rec_size; ii++) delete[] inv_sub[ii]; delete[] inv_sub;

                    std::vector<int> newly_added;
                    for (size_t ii = 0; ii < dc.size(); ++ii) {
                        if (dc[ii].size() >= 2) {
                            if (dc[ii][0] >= (size_t)dec_size) continue;
                            int tol = cl1_oligo[dc[ii][0]];
                            for (size_t jj = 1; jj < dc[ii].size(); ++jj) {
                                int raw_idx = dc[ii][jj];
                                if (raw_idx < dec_size) continue;
                                int inv_lid = invalid_read[raw_idx - dec_size];
                                if (retired[inv_lid]) continue;
                                auto& cl = valid_cl[tol];
                                if (std::find(cl.begin(), cl.end(), inv_lid) == cl.end()) {
                                    cl.push_back(inv_lid);
                                    valid_cl_global[tol].push_back(L2G(inv_lid));
                                    if (!mark[inv_lid]) { mark[inv_lid] = 1; selected.push_back(inv_lid); }
                                    newly_added.push_back(inv_lid);
                                }
                            }
                        }
                    }
                    n_reclustered += (long)newly_added.size();
                    sprintf(msg, "Edit-clustering added %d reads\n", (int)newly_added.size());
                    logger->info(msg);

                    std::unordered_set<int> moved_back_to_invalid;
                    for (int nlid : newly_added) {
                        int tol = -1;
                        for (int ol = 0; ol < num_oligo; ++ol) {
                            if (std::find(valid_cl[ol].begin(), valid_cl[ol].end(), nlid) != valid_cl[ol].end()) { tol = ol; break; }
                        }
                        if (tol == -1) continue;
                        if (flags.use_indel_correction) {
                            for (int cc = 0; cc <= cycle; ++cc) {
                                if (!decoded_ok[cc]) continue;
                                char ob = fix_sequences[nlid][cc], db = dec_seq[cc][tol];
                                if (kKeepOrgSeq) org_sequences[nlid][cc] = db;
                                int indel_ret = process_cluster_indel_correction(nlid, cc+1, cc, tol, db, ob,
                                    trackers, fix_sequences, phase_offset, retired, classification_stats,
                                    L2G, ncycles, dec_seq, decoded_ok, pcfg,
                                    valid_cl, selected, mark, invalid_read,
                                    flags.use_high_error_retire, cycle, true, false);

                                if (indel_ret == 0) {
                                    if (!retired[nlid]) moved_back_to_invalid.insert(nlid);
                                    break;
                                }
                            }
                        }
                    }
                    for (int nid : newly_added) {
                        if (moved_back_to_invalid.count(nid)) continue;
                        auto it = std::find(invalid_read.begin(), invalid_read.end(), nid);
                        if (it != invalid_read.end()) invalid_read.erase(it);
                    }

                    failed_cycle_count = 0;

                    if (has_failed_cycles) {
                        auto t_rt0 = sclock::now();
                        int retro_cnt = retry_failed_cycles(cycle, index_half, N, rank, n_shortening, num_oligo,
                         all_index, save_idx, decoded_ok, valid_cl, retired,
                         fix_sequences, phase_offset, dec_seq, temp_message,
                         err_log, H, chks, iter, iter_bit, iter_frame, iter_check,
                         logger, MaxIteration, trackers, flags, pcfg, frame_ok, false, &w_read);
                        {
                            bool any_failed = false;
                            for (int pc = index_half; pc <= cycle; pc++) if (!decoded_ok[pc]) { any_failed = true; break; }
                            if (rel_on && any_failed && cal_available()) {
                                sprintf(msg, "[CAL] retro-decode at cycle %d (%s)", cycle + 1, w_cal_desc().c_str());
                                logger->info(msg);
                                retro_cnt += retry_failed_cycles(cycle, index_half, N, rank, n_shortening, num_oligo,
                                    all_index, save_idx, decoded_ok, valid_cl, retired,
                                    fix_sequences, phase_offset, dec_seq, temp_message,
                                    err_log, H, chks, iter, iter_bit, iter_frame, iter_check,
                                    logger, MaxIteration, trackers, flags, pcfg, frame_ok, false, &w_cal);
                            }
                        }
                        T.retro += wall_since(t_rt0);
                        update_frame_milestones(cycle);

                        if (retro_cnt > 0) {
                            zero_ber_stream_cnt += retro_cnt;
                            double elapsed_retro = double(clock() - program_start) / CLOCKS_PER_SEC;
                            double throughput_retro = (elapsed_retro > 0.0)
                                                    ? (double)zero_ber_stream_cnt / elapsed_retro
                                                    : 0.0;
                            if (throughput_file.is_open()) {
                                throughput_file << (cycle + 1) << ","
                                                << std::fixed << std::setprecision(6) << elapsed_retro << ","
                                                << zero_ber_stream_cnt << ","
                                                << throughput_retro << ","
                                                << 0 << ","
                                                << 0 << ","
                                                << wall_since(g_wall_start) << ","
                                                << frames_ok_cnt << "\n";
                            }
                            sprintf(msg, "Retro-decode: %d streams succeeded after edit-clustering at cycle %d",
                                    retro_cnt, cycle+1);
                            logger->info(msg);
                        }

                        has_failed_cycles = false;
                        for (int past_c = index_half; past_c < cycle; past_c++) {
                            if (!decoded_ok[past_c]) { has_failed_cycles = true; break; }
                        }
                    }
                }
            }
            T.recluster_block += wall_since(t_rc0);
        }

        clock_t decoding_end = clock();
        double cycle_time = double(decoding_end - decoding_start) / CLOCKS_PER_SEC;
        double elapsed = double(decoding_end - program_start) / CLOCKS_PER_SEC;
        sprintf(msg, "Cycle %d: %.2f sec (total elapsed: %.2f sec)\n", cycle+1, cycle_time, elapsed);
        logger->info(msg);
    }

    {
        std::vector<int> lid2ol(nobj, -1);
        for (int ol = 0; ol < num_oligo; ++ol)
            for (int lid : valid_cl[ol]) lid2ol[lid] = ol;
        for (int lid = 0; lid < nobj; ++lid) {
            if (retired[lid] || !trackers[lid].active || lid2ol[lid] < 0) continue;
            classification_stats.n_timeout++;
        }
    }


    {
        long n_retired_total = 0;
        for (int lid = 0; lid < nobj; ++lid) n_retired_total += retired[lid];
        const double t_total = wall_since(g_wall_start);
        const double cpu_total = double(clock() - program_start) / CLOCKS_PER_SEC;
        const double t_llr = T.llr_block - T.tracking;
        const double t_recluster = T.recluster_block - T.retro;

        std::string sum_name = output_prefix + "summary_" + run_tag + ".csv";
        std::ofstream sf(sum_name);
        if (sf.is_open()) {
            sf << "savesuffix,rsn,seed,ncycles,"
                  "use_indel_correction,use_edit_clustering,use_reliability_pruning,use_filtered_llr,"
                  "use_chastity_filter,use_high_error_retire,"
                  "extent_num,align_max_len,phase2_ratio1,phase2_ratio2,"
                  "n_frames,frames_ok,perfect_recovery,frame_err_first_pass,"
                  "first_frame_cycle,first_frame_wall_sec,full_recovery_cycle,full_recovery_wall_sec,"
                  "n_reads,n_crc_valid_reads,n_invalid_initial,n_reclustered,"
                  "n_retired_total,n_retired_chastity,"
                  "n_high_error_retired,n_high_error_kept,n_pruned,"
                  "n_corr_sub,n_corr_del,n_corr_ins,n_timeout,"
                  "t_basecall,t_index_cluster,t_tracking,t_llr,t_ldpc,t_reliability,t_pruning,"
                  "t_recluster,t_retro_decode,t_total_wall,cpu_total_sec\n";
            sf << savesuffix << "," << rsn << "," << rand_seed << "," << ncycles << ","
               << flags.use_indel_correction << "," << flags.use_edit_clustering << ","
               << flags.use_reliability_pruning << "," << flags.use_filtered_llr << ","
               << flags.use_chastity_filter << "," << flags.use_high_error_retire << ","
               << pcfg.extent_num << "," << pcfg.align_max_len << ","
               << pcfg.phase2_ratio1 << "," << pcfg.phase2_ratio2 << ","
               << NCW << "," << frames_ok_cnt << "," << (frames_ok_cnt == NCW ? 1 : 0) << ","
               << frame_err_first_pass << ","
               << (first_frame_cycle >= 0 ? first_frame_cycle + 1 : -1) << "," << first_frame_wall << ","
               << (full_recovery_cycle >= 0 ? full_recovery_cycle + 1 : -1) << "," << full_recovery_wall << ","
               << nobj << "," << n_crc_valid_reads << "," << n_invalid_initial << "," << n_reclustered << ","
               << n_retired_total << "," << n_retired_chastity << ","
               << classification_stats.n_high_error_retired << "," << classification_stats.n_high_error_kept << ","
               << n_pruned << ","
               << classification_stats.n_corr_sub << "," << classification_stats.n_corr_del << ","
               << classification_stats.n_corr_ins << "," << classification_stats.n_timeout << ","
               << std::fixed << std::setprecision(3)
               << T.basecall << "," << T.index_cluster << "," << T.tracking << "," << t_llr << ","
               << T.ldpc << "," << T.reliability << "," << T.pruning << ","
               << t_recluster << "," << T.retro << "," << t_total << "," << cpu_total << "\n";
        } else {
            fprintf(stderr, "Warning: cannot open summary file: %s\n", sum_name.c_str());
        }
        sprintf(msg, "Summary: frames_ok=%d/%d, perfect=%d, high_error_retired=%ld, kept=%ld, wall=%.1fs",
                frames_ok_cnt, NCW, (frames_ok_cnt == NCW ? 1 : 0),
                classification_stats.n_high_error_retired, classification_stats.n_high_error_kept,
                t_total);
        logger->info(msg);
    }

    if (r2_on) {
        const auto t_r2_wall0 = sclock::now();
        delete[] sequence; sequence = nullptr;
        double t_r2_basecall = 0, t_r2_track = 0, t_r2_ldpc = 0, t_r2_recluster = 0, t_r2_retro = 0;

        const int idx_len   = pcfg.i7_index_cycles;
        const int r2_len    = pcfg.r2_cycles;
        const int idx_start = ncycles;
        const int r2_start  = ncycles + idx_len;
        const int last_pos  = n_pos - 1;
        const int r2_use    = std::min(r2_len, n_pos);
        auto pos_of = [&](int k) { return last_pos - k; };
        auto has_truth = [&](int p) {
            return p >= index_half && (p - index_half) * 2 + 1 < n_msg_lines;
        };

        if (pcfg.oligo_len != ncycles + 1) {
            sprintf(msg, "[R2] Warning: OLIGO_LEN=%d but ncycles=%d; R2 cycle 2 will not be R1 cycle %d",
                    pcfg.oligo_len, ncycles, ncycles);
            logger->info(msg);
        }
        sprintf(msg, "[R2] index CIF %d-%d, R2 CIF %d-%d; R2 cycle 1 -> position %d",
                idx_start + 1, idx_start + idx_len, r2_start + 1, r2_start + r2_len, last_pos + 1);
        logger->info(msg);

        frame_ok.resize(NCW_total, 0);
        for (int lid = 0; lid < nobj; ++lid) { trackers[lid].cleanup(); trackers[lid].mis_num = 0; }
        if (rel_on) rel_reset();

        std::vector<float> seg_prob((size_t)nobj * ncol), seg_sig((size_t)nobj * ncol);

        auto free_abs = [&](int a) {
            if (a < 0 || a >= n_cif_total) return;
            if (y[a]) { delete[] y[a]; y[a] = nullptr; }
            if (yc[a])    { delete[] yc[a];    yc[a]    = nullptr; }
            free_e(e[a]);
        };

        auto basecall_segment = [&](seg& sg, int rel, const std::vector<int>& list) {
            n_bc_last = 0;
            for (int t = 0; t < (int)tiles.size(); t++) {
                int ws = sg.ws[t];
                int first = std::max(0, rel - ws / 2);
                int last  = std::min(sg.len - 1, first + ws - 1);
                for (int c = first; c <= last; c++) {
                    load_cycle_raw(sg.start + c);
                    if (!yc[sg.start + c]) yc[sg.start + c] = new float[slot_elems()]();
                }
            }
            for (int t = 0; t < (int)tiles.size(); t++) {
                if (sampled_per_tile[t].empty()) continue;
                int ws = sg.ws[t];
                int firstData = std::max(0, rel - ws / 2);
                int numData   = std::min(ws, sg.len - firstData);

                std::vector<int> tile_active = tile_slots(t, list);
                n_bc_last += (long)tile_active.size();
                if (tile_active.empty()) continue;

                for (int c = firstData; c < firstData + numData; c++) {
                    if (flags.use_matrix_correction && !sg.cor[t][c]) {
                        sg.bc[t]->xtalk(
                            &y[sg.start + firstData], *sg.mi[t],
                            &yc[sg.start + firstData], tile_active.data(),
                            (int)tile_active.size(), ncol, c - firstData, firstData);
                        sg.cor[t][c] = true;
                    }
                }
                float** input_signal = flags.use_matrix_correction
                                     ? &yc[sg.start + firstData]
                                     : &y[sg.start + firstData];
                sg.bc[t]->call(
                    input_signal, &e[sg.start + firstData],
                    *sg.mi[t], tile_active.data(),
                    (int)tile_active.size(), n_slots, ncol, rel,
                    sg.seq, seg_prob.data(), seg_sig.data(),
                    numData, firstData);
            }
            int finished = rel - sg.maxws / 2;
            if (finished >= 0) {
                free_abs(sg.start + finished);
                for (int t = 0; t < (int)tiles.size(); t++) sg.cor[t][finished] = false;
            }
        };

        auto drop_retired_from_lists = [&]() {
            for (auto& cl : valid_cl)
                cl.erase(std::remove_if(cl.begin(), cl.end(), [&](int l) { return retired[l] != 0; }), cl.end());
            std::vector<int> keep;
            keep.reserve(selected.size());
            for (int l : selected) { if (retired[l]) mark[l] = 0; else keep.push_back(l); }
            selected.swap(keep);
            invalid_read.erase(std::remove_if(invalid_read.begin(), invalid_read.end(),
                               [&](int l) { return retired[l] != 0; }), invalid_read.end());
        };

        auto pool_list = [&]() {
            std::vector<int> v;
            for (int id : selected)     if (!retired[id]) v.push_back(id);
            for (int id : invalid_read) if (!retired[id]) v.push_back(id);
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
            return v;
        };

        long n_i7_checked = 0, n_i7_match = 0, n_i7_retired = 0;
        {
            auto t0 = sclock::now();
            seg seg_idx;
            seg_idx.start = idx_start; seg_idx.len = idx_len;
            seg_idx.init((int)tiles.size(), nobj);
            for (int t = 0; t < (int)tiles.size(); t++) {
                build_seg(tiles[t], tiles[t].pq, idx_len, ncol, flags,
                                     seg_idx.bc[t], seg_idx.mi[t], seg_idx.ws[t]);
                seg_idx.maxws = std::max(seg_idx.maxws, seg_idx.ws[t]);
            }
            const std::vector<int> i7_list = pool_list();
            compact_slots(i7_list, nullptr, "R2 start");
            for (int rel = 0; rel < idx_len; rel++) basecall_segment(seg_idx, rel, i7_list);

            const std::string& want = pcfg.i7_expected;
            const int cmp_len = std::min(idx_len, (int)want.size());
            std::unordered_map<std::string, long> i7_hist;
            for (int lid : i7_list) {
                if (retired[lid]) continue;
                std::string s(idx_len, 'N');
                for (int r = 0; r < idx_len; r++) s[r] = (char)seg_idx.seq[(size_t)r * n_slots + slot_of[lid]];
                i7_hist[s]++;
                n_i7_checked++;
                int mm = 0;
                for (int r = 0; r < cmp_len; r++) if (s[r] != want[r]) mm++;
                if (mm <= 1) n_i7_match++;
                else { retired[lid] = 1; n_i7_retired++; }
            }
            drop_retired_from_lists();
            compact_slots(pool_list(), nullptr, "after i7 filter");

            std::vector<std::pair<long, std::string>> top;
            for (auto& kv : i7_hist) top.push_back({kv.second, kv.first});
            std::sort(top.rbegin(), top.rend());
            logger->info("[R2] i7 read: most frequent sequences (as read)");
            for (int r = 0; r < (int)top.size() && r < 10; r++) {
                sprintf(msg, "[R2]   %s  %ld (%.2f%%)", top[r].second.c_str(), top[r].first,
                        n_i7_checked ? 100.0 * top[r].first / n_i7_checked : 0.0);
                logger->info(msg);
            }
            sprintf(msg, "[R2] i7 filter '%s' (max mismatch 1): kept %ld / %ld, retired %ld",
                    want.c_str(), n_i7_match, n_i7_checked, n_i7_retired);
            logger->info(msg);

            seg_idx.release();
            for (int a = idx_start; a < idx_start + idx_len; a++) free_abs(a);
            t_r2_basecall += wall_since(t0);
        }

        const int r2_est = std::min(index_half, r2_len);
        std::vector<rates> r2_params(tiles.size());
        std::vector<int> r2_param_estimated(tiles.size(), 0);
        {
            auto t0 = sclock::now();
            const bool do_ph = flags.use_phasing_correction;
            std::vector<std::vector<std::vector<float>>> est(tiles.size());

            std::vector<uint8_t> in_pool(nobj, 0);
            for (auto& cl : valid_cl) for (int lid : cl) if (!retired[lid]) in_pool[lid] = 1;
            for (int lid : invalid_read) if (!retired[lid]) in_pool[lid] = 1;
            std::vector<std::vector<int>> est_rows(tiles.size());
            for (int t = 0; t < (int)tiles.size(); t++)
                for (auto& sr : sampled_per_tile[t])
                    if (in_pool[sr.local_idx]) est_rows[t].push_back(sr.intra_tile_idx);
            {
                long tot = 0;
                for (auto& v : est_rows) tot += (long)v.size();
                sprintf(msg, "[R2] phasing estimation reads (valid + invalid, not retired): %ld", tot);
                logger->info(msg);
            }

            for (int k = 0; k < r2_est; k++) {
                const int a = r2_start + k;
                if (!y[a]) {
                    y[a] = new float[slot_elems()]();
                    e[a]        = new_e(slot_elems());
                }
                for (int t = 0; t < (int)tiles.size(); t++) {
                    uint32_t tile_nc = 0; int err = 0;
                    float* tile_data = read_cif(
                        tiles[t].root.c_str(), tiles[t].lane, tiles[t].id,
                        a + 1, &tile_nc, &err);
                    if (!tile_data || err) {
                        fprintf(stderr, "Error reading CIF tile %d_%04d cycle %d\n",
                                tiles[t].lane, tiles[t].id, a + 1);
                        if (tile_data) delete[] tile_data;
                        continue;
                    }
                    for (auto& sr : sampled_per_tile[t]) {
                        const int sl = slot_of[sr.local_idx];
                        if (sl < 0) continue;
                        memcpy(&y[a][(size_t)sl * ncol],
                               &tile_data[(size_t)sr.intra_tile_idx * ncol], rowBytes);
                    }
                    if (do_ph && (int)est_rows[t].size() >= 500) {
                        if (est[t].empty()) est[t].resize(r2_est);
                        auto& dst = est[t][k];
                        dst.resize(est_rows[t].size() * (size_t)ncol);
                        for (size_t r = 0; r < est_rows[t].size(); r++)
                            memcpy(&dst[r * ncol], &tile_data[(size_t)est_rows[t][r] * ncol], rowBytes);
                    }
                    delete[] tile_data;
                }
                fprintf(stderr, "  [R2] loaded estimation cycle %d (CIF %d)\n", k + 1, a + 1);
            }

            for (int t = 0; t < (int)tiles.size(); t++) {
                r2_params[t] = tiles[t].pq;
                if (!do_ph) {
                    r2_params[t].p = 0.0; r2_params[t].q = 0.0;
                    continue;
                }
                if (est[t].empty() || (int)est[t].size() < r2_est) {
                    sprintf(msg, "[R2] Tile %d_%04d: %d estimation reads (< 500), using R1 phasing",
                            tiles[t].lane, tiles[t].id, (int)est_rows[t].size());
                    logger->info(msg);
                    continue;
                }
                tile tmp = tiles[t];
                tmp.pf = false;
                est_pq(tmp, est[t], (int)est_rows[t].size(), ncol, r2_est, logger);
                if (tmp.pq.p == 0.0 && tmp.pq.q == 0.0) {
                    sprintf(msg, "[R2] Tile %d_%04d: R2 phasing estimation failed, using R1 phasing",
                            tiles[t].lane, tiles[t].id);
                    logger->info(msg);
                    continue;
                }
                r2_params[t] = tmp.pq;
                r2_param_estimated[t] = 1;
                est[t].clear(); est[t].shrink_to_fit();
            }

            t_r2_basecall += wall_since(t0);
        }

        seg seg_r2;
        seg_r2.start = r2_start; seg_r2.len = r2_len;
        seg_r2.init((int)tiles.size(), nobj);
        for (int t = 0; t < (int)tiles.size(); t++) {
            build_seg(tiles[t], r2_params[t], r2_len, ncol, flags,
                                 seg_r2.bc[t], seg_r2.mi[t], seg_r2.ws[t]);
            seg_r2.maxws = std::max(seg_r2.maxws, seg_r2.ws[t]);
            sprintf(msg, "[R2] Tile %d_%04d: READY ws=%d, phasing=%.4f/%.4f",
                    tiles[t].lane, tiles[t].id, seg_r2.ws[t],
                    r2_params[t].p, r2_params[t].q);
            logger->info(msg);
        }

        std::vector<std::vector<char>>& fix2 = fix_sequences;
        for (int lid = 0; lid < nobj; ++lid) {
            if (retired[lid] || slot_of[lid] < 0) {
                std::vector<char>().swap(fix2[lid]);
                continue;
            }
            fix2[lid].clear();
            fix2[lid].reserve(r2_len + 8);
        }
        std::vector<int> phase_offset2(nobj, 0);
        std::vector<char*> dec2(r2_use, nullptr);
        std::vector<char*> temp_message2(2 * r2_use, nullptr);
        std::vector<uint8_t> decoded_ok2(r2_use, 0), frame_ok2(2 * r2_use, 0);
        for (int k = 0; k < r2_use; k++) {
            const int p = pos_of(k);
            dec2[k] = dec_seq[p];
            if (has_truth(p)) {
                temp_message2[2 * k]     = temp_message[(p - index_half) * 2];
                temp_message2[2 * k + 1] = temp_message[(p - index_half) * 2 + 1];
            }
        }

        auto sync_from = [&]() {
            for (int k = 0; k < r2_use; k++) {
                const int p = pos_of(k);
                decoded_ok2[k] = (decoded_ok[p] || (p >= index_half && !has_truth(p))) ? 1 : 0;
                if (p >= index_half && has_truth(p)) {
                    frame_ok2[2 * k]     = frame_ok[(p - index_half) * 2];
                    frame_ok2[2 * k + 1] = frame_ok[(p - index_half) * 2 + 1];
                }
            }
        };
        auto sync_to = [&]() {
            for (int k = 0; k < r2_use; k++) {
                const int p = pos_of(k);
                if (p < index_half || !has_truth(p)) continue;
                if (decoded_ok2[k]) decoded_ok[p] = 1;
                if (frame_ok2[2 * k])     frame_ok[(p - index_half) * 2]     = 1;
                if (frame_ok2[2 * k + 1]) frame_ok[(p - index_half) * 2 + 1] = 1;
            }
        };
        sync_from();

        std::vector<uint8_t> is_target(n_pos, 0), was_target(n_pos, 0);
        std::vector<int> recovered_k(n_pos, -1);
        std::vector<std::string> recovered_src(n_pos, "");
        std::vector<int8_t> r2_stream_ok(n_pos, -1);
        int n_targets = 0, n_r1_failed = 0, n_new = 0;
        for (int p = index_half; p <= last_pos; p++) {
            if (decoded_ok[p]) continue;
            if (!has_truth(p)) {
                sprintf(msg, "[R2] position %d: no ground-truth message line, skipped", p + 1);
                logger->info(msg);
                continue;
            }
            was_target[p] = 1;
            if (p < ncycles) { n_r1_failed++; is_target[p] = 1; n_targets++; }
            else n_new++;
        }
        int remaining = n_targets;
        {
            std::string lst, lst_new;
            for (int p = 0; p < n_pos; p++) if (was_target[p]) (p < ncycles ? lst : lst_new) += std::to_string(p + 1) + " ";

            std::string line = "[R2] R1-failed positions: " + std::to_string(n_r1_failed) + " [" + lst
                             + "]; not read in R1: " + std::to_string(n_new) + " [" + lst_new
                             + "]; stop when R1-failed positions are recovered";
            logger->info(line.c_str());
        }

        auto on_decoded = [&](int pp, int k_now, const char* src) {
            if (!was_target[pp] || recovered_k[pp] >= 0) return;
            recovered_k[pp] = k_now; recovered_src[pp] = src;
            if (is_target[pp]) { is_target[pp] = 0; remaining--; }
            sprintf(msg, "[R2] position %d recovered (%s) at R2 cycle %d (CIF %d), remaining=%d",
                    pp + 1, src, k_now + 1, r2_start + k_now + 1, remaining);
            logger->info(msg);
        };
        auto count_frames_ok = [&]() { int c = 0; for (uint8_t f : frame_ok) c += f; return c; };
        long n_r2_dec_frames = 0, n_r2_dec_frames_ok = 0;
        long n_r2_validate_checked = 0, n_r2_validate_ejected = 0, n_r2_retracked = 0;


        cstats stats2;
        long n_reclustered2 = 0;
        bool first_clust2 = false, first_fail2 = false, has_failed2 = false;
        int  failed_count2 = 0, fail_clust_done2 = 0;


        int  stop_k = -1, last_k = -1;
        double done_wall = -1;

        const int r2_min_k = std::min(20, r2_use) - 1;
        int all_recovered_k = (remaining == 0) ? -2 : -1;
        for (int k = 0; k < r2_use; ++k) {
            last_k = k;
            const auto t_cyc0 = sclock::now();
            const int p = pos_of(k);
            const bool target = (p >= index_half) && has_truth(p);

            std::vector<int> active_union;
            active_union.reserve(selected.size() + invalid_read.size());
            for (int id : selected)     if (!retired[id]) active_union.push_back(id);
            for (int id : invalid_read) if (!retired[id]) active_union.push_back(id);
            std::sort(active_union.begin(), active_union.end());
            active_union.erase(std::unique(active_union.begin(), active_union.end()), active_union.end());

            { auto t0 = sclock::now();
              compact_slots(active_union, &seg_r2, "R2");
              basecall_segment(seg_r2, k, active_union);
              for (int id : active_union)
                  fix2[id].push_back(complement_base((char)seg_r2.seq[(size_t)k * n_slots + slot_of[id]]));
              t_r2_basecall += wall_since(t0); }

            const bool blind_now = k >= 1 && !decoded_ok2[k - 1];
            long n_blind_kept = 0;
            auto t_tr0 = sclock::now();

            if (target) {
                for (i = 0; i < n_shortening; i++) {
                    received_LR1[i] = 30.0; received_LR2[i] = 30.0;
                }
            }
            for (i = n_shortening; i < N; i++) {
                if (all_index[i] == 2 || valid_cl[save_idx[i]].empty()) {
                    if (target) { received_LR1[i] = 0.0; received_LR2[i] = 0.0; }
                    continue;
                }
                const int ol = save_idx[i];
                double z1 = 0, o1 = 0, z2 = 0, o2 = 0;

                for (j = 0; j < (int)valid_cl[ol].size(); j++) {
                    const int tcl = valid_cl[ol][j];
                    if (retired[tcl]) continue;
                    int ret = 1;
                    if (flags.use_indel_correction && k >= 1) {
                        const int ref = k - 1;
                        if (ref < (int)fix2[tcl].size()) {
                            char ob = fix2[tcl][ref];
                            char db = decoded_ok2[ref] ? dec2[ref][ol] : 'N';
                            ret = process_cluster_indel_correction(
                                tcl, k, ref, ol, db, ob,
                                trackers, fix2, phase_offset2,
                                retired, stats2, L2G, r2_use, dec2.data(), decoded_ok2, pcfg,
                                valid_cl, selected, mark, invalid_read,
                                flags.use_high_error_retire, k, false, true);
                        }
                    }
                    if (ret == 0) { --j; continue; }
                    if (ret == 2) {
                        if (!blind_now) continue;
                        n_blind_kept++;
                    }
                    if (!target) continue;
                    if (k >= (int)fix2[tcl].size()) continue;
                    char obs = fix2[tcl][k];
                    count_base_w(obs, w_read[tcl], z1, o1, z2, o2);
                }
                if (!target) continue;

                received_LR1[i] = (z1 - o1) * err_log; received_LR2[i] = (z2 - o2) * err_log;
            }
            t_r2_track += wall_since(t_tr0);

            if (target) {
                auto t0 = sclock::now();
                const int f1i = (p - index_half) * 2;
                long e1 = 0, e2 = 0;
                long te1 = 0, te2 = 0;

                iter[ldpc_decode(H, received_LR1, bit_stream_trans1, chks, &e1, &te1, iter_bit, iter_frame, iter_check,
                                  temp_message[f1i], rank, n_shortening, MaxIteration)]++;
                iter[ldpc_decode(H, received_LR2, bit_stream_trans2, chks, &e2, &te2, iter_bit, iter_frame, iter_check,
                                  temp_message[f1i + 1], rank, n_shortening, MaxIteration)]++;

                {
                    if (rel_on && (e1 > 0 || e2 > 0) && cal_available()) {
                        const long b1 = e1, b2 = e2;
                        std::vector<double> c1, c2;
                        build_llr_w([&](int lid) -> char {
                                        return (k < (int)fix2[lid].size()) ? fix2[lid][k] : 'N';
                                    }, w_cal, c1, c2);
                        decode_failed_frames(c1, c2, temp_message[f1i], temp_message[f1i + 1], e1, e2, te1, te2);
                        sprintf(msg, "[CAL] R2 cycle %d retry with %s: unsat1 %ld -> %ld, unsat2 %ld -> %ld",
                                k + 1, w_cal_desc().c_str(),
                                b1, e1, b2, e2);
                        logger->info(msg);
                    }
                }
                t_r2_ldpc += wall_since(t0);

                const bool was_decoded = decoded_ok[p] != 0;
                const int  ok_before   = count_frames_ok();
                n_r2_dec_frames    += 2;

                const bool ok_e1 = (e1 == 0 && te1 == 0), ok_e2 = (e2 == 0 && te2 == 0);
                n_r2_dec_frames_ok += ok_e1 + ok_e2;
                r2_stream_ok[p] = (ok_e1 && ok_e2) ? 1 : 0;

                if (ok_e1) frame_ok[f1i] = 1;
                if (ok_e2) frame_ok[f1i + 1] = 1;
                if (e1 == 0 && e2 == 0 && !was_decoded) {
                    decoded_ok[p] = 1;
                    int dec_cnt = 0;
                    for (j = n_shortening; j < N; j++) {
                        if (all_index[j] == 0) {
                            int b1 = bit_stream_trans1[j], b2 = bit_stream_trans2[j];
                            if (!b1 && !b2)      dec_seq[p][dec_cnt] = 'A';
                            else if (!b1 && b2)  dec_seq[p][dec_cnt] = 'C';
                            else if (b1 && !b2)  dec_seq[p][dec_cnt] = 'G';
                            else                 dec_seq[p][dec_cnt] = 'T';
                            dec_cnt++;
                        }
                    }
                }
                if (e1 > 0 || e2 > 0) {
                    failed_count2++; first_fail2 = true;
                    if (!decoded_ok[p]) has_failed2 = true;
                }
                sync_from();

                const int ok_after = count_frames_ok();
                zero_ber_stream_cnt += (ok_after - ok_before);
                if (throughput_file.is_open()) {
                    double el = double(clock() - program_start) / CLOCKS_PER_SEC;
                    throughput_file << (r2_start + k + 1) << ","
                                    << std::fixed << std::setprecision(6) << el << ","
                                    << zero_ber_stream_cnt << ","
                                    << (el > 0.0 ? (double)zero_ber_stream_cnt / el : 0.0) << ","
                                    << te1 << "," << te2 << ","
                                    << wall_since(g_wall_start) << ","
                                    << ok_after << "\n";
                }

                const char* st = !was_target[p] ? "R1 ok" : (p < ncycles ? "R1 failed" : "not read in R1");
                sprintf(msg, "[R2] cycle %d (CIF %d) -> position %d [%s]: BER1=%ld, BER2=%ld, unsat1=%ld, unsat2=%ld%s",
                        k + 1, r2_start + k + 1, p + 1, st, te1, te2, e1, e2, "");
                logger->info(msg);
                if (e1 == 0 && e2 == 0 && !was_decoded) on_decoded(p, k, "stream");
            }

            if (rel_on) {
                auto obs_r2 = [&](int lid) -> char {
                    return (k < (int)fix2[lid].size()) ? fix2[lid][k] : 'N';
                };
                if (decoded_ok2[k]) {
                    rel_observe(obs_r2, [&](int ol) -> char { return dec2[k][ol]; });
                } else if (target) {
                    rel_build_tentative(received_LR1, received_LR2);
                    rel_observe(obs_r2, [&](int ol) -> char { return rel_tent[ol]; });
                }
                rel_refresh();
            }

            auto t_rc0 = sclock::now();
            bool do_clust = false;
            if (flags.use_edit_clustering) {
                if (k == 19) do_clust = true;
                else if (first_clust2) {
                    if (!first_fail2) do_clust = (k > 19 && (k - 19) % pcfg.edit_period == 0);
                    else              do_clust = (fail_clust_done2 < 2 && failed_count2 >= 2);
                }
            }
            if (do_clust) {
                if (first_fail2) fail_clust_done2++;
                first_clust2 = true;
                failed_count2 = 0;

                int seq_start = (k == 19) ? 0 : std::max(0, k - pcfg.edit_period + 1);
                std::vector<int> vdc;
                for (int c = seq_start; c <= k; c++) if (decoded_ok2[c] && decoded_ok[pos_of(c)]) vdc.push_back(c);
                const int seq_len = (int)vdc.size();

                const bool use_cons = (k == 19) && (seq_len < 16);
                std::vector<int> win;
                if (use_cons) for (int c = seq_start; c <= k; c++) win.push_back(c);
                else          win = vdc;
                const int win_len = (int)win.size();
                std::vector<std::string> cons;
                if (use_cons) {
                    cons.assign(num_oligo, std::string());
                    long n_cons = 0;
                    for (int ol = 0; ol < num_oligo; ++ol) {
                        bool any = false;
                        for (int lid : valid_cl[ol]) if (!retired[lid]) { any = true; break; }
                        if (!any) continue;
                        std::string r(win_len, 'A');
                        for (int gi = 0; gi < win_len; gi++) {
                            const int c = win[gi];
                            if (decoded_ok2[c] && decoded_ok[pos_of(c)]) { r[gi] = dec2[c][ol]; continue; }
                            int cnt[4] = {0, 0, 0, 0};
                            for (int lid : valid_cl[ol]) {
                                if (retired[lid] || c >= (int)fix2[lid].size()) continue;
                                switch (fix2[lid][c]) {
                                    case 'A': cnt[0]++; break; case 'C': cnt[1]++; break;
                                    case 'G': cnt[2]++; break; case 'T': cnt[3]++; break;
                                    default: break;
                                }
                            }
                            int best = 0;
                            for (int b = 1; b < 4; b++) if (cnt[b] > cnt[best]) best = b;
                            r[gi] = "ACGT"[best];
                        }
                        cons[ol] = r;
                        n_cons++;
                    }
                    sprintf(msg, "[R2] first clustering at R2 cycle %d: %d decoded positions (< %d) -> "
                                 "majority-consensus reference over %d positions for %ld oligos",
                            k + 1, seq_len, 16, win_len, n_cons);
                    logger->info(msg);
                }
                auto ref_at = [&](int ol, int gi) -> char {
                    return use_cons ? cons[ol][gi] : dec2[win[gi]][ol];
                };

                if (k == 19 && win_len > 0) {
                    const int thr = 2;
                    long n_chk = 0, n_ej = 0, n_trk = 0, n_small = 0;
                    std::vector<char> rw(win_len), dw(win_len);
                    for (int ol = 0; ol < num_oligo; ++ol) {
                        if (use_cons && cons[ol].empty()) continue;
                        auto& cl = valid_cl[ol];
                        if (use_cons) {
                            int act = 0;
                            for (int lid : cl) if (!retired[lid]) act++;
                            if (act < 3) { n_small += act; continue; }
                        }
                        for (size_t jj = 0; jj < cl.size(); ) {
                            const int lid = cl[jj];
                            if (retired[lid]) { jj++; continue; }
                            if (trackers[lid].active) { n_trk++; jj++; continue; }
                            const auto& fs = fix2[lid];
                            for (int gi = 0; gi < win_len; gi++) {
                                const int c = win[gi];
                                rw[gi] = (c < (int)fs.size()) ? fs[c] : 'N';
                                dw[gi] = ref_at(ol, gi);
                            }
                            n_chk++;
                            if (window_edit_distance(rw, dw, thr) > thr) {
                                cl.erase(cl.begin() + jj);
                                invalid_read.push_back(lid);
                                trackers[lid].cleanup();
                                n_ej++;
                                continue;
                            }
                            jj++;
                        }
                    }
                    n_r2_validate_checked += n_chk;
                    n_r2_validate_ejected += n_ej;
                    sprintf(msg, "[R2] cluster validation at R2 cycle %d (%s): checked %ld, ejected %ld "
                                 "(edit distance > %d over %d positions), skipped %ld under tracking, %ld in clusters < 3",
                            k + 1, use_cons ? "consensus" : "decoded", n_chk, n_ej, thr, win_len, n_trk, n_small);
                    logger->info(msg);
                }

                std::vector<int> cl1_oligo;
                for (int ol = 0; ol < num_oligo; ++ol) {
                    if (use_cons && cons[ol].empty()) continue;
                    cl1_oligo.push_back(ol);
                }
                const int dec_size = (int)cl1_oligo.size(), rec_size = (int)invalid_read.size();
                if (win_len > 0 && dec_size > 0 && rec_size > 0) {
                    char** cl1_sub = new char*[dec_size];
                    for (int ii = 0; ii < dec_size; ii++) {
                        cl1_sub[ii] = new char[win_len + 2];
                        for (int gi = 0; gi < win_len; gi++) cl1_sub[ii][gi] = ref_at(cl1_oligo[ii], gi);
                        cl1_sub[ii][win_len] = '\n'; cl1_sub[ii][win_len + 1] = '\0';
                    }
                    char** inv_sub = new char*[rec_size];
                    for (int ii = 0; ii < rec_size; ii++) {
                        inv_sub[ii] = new char[win_len + 2];
                        const auto& fs = fix2[invalid_read[ii]];
                        for (int gi = 0; gi < win_len; gi++) {
                            int c = win[gi];
                            inv_sub[ii][gi] = (c < (int)fs.size()) ? acgt_or_filler(fs[c]) : 'A';
                        }
                        inv_sub[ii][win_len] = '\n'; inv_sub[ii][win_len + 1] = '\0';
                    }
                    sprintf(msg, "[R2] Edit-clustering at R2 cycle %d: valid_dec_cycles=%d, window=%d (%s), dec=%d, inv=%d",
                            k + 1, seq_len, win_len, use_cons ? "consensus" : "decoded", dec_size, rec_size);
                    logger->info(msg);

                    std::vector<std::vector<int>> dc; std::vector<int> uv;
                    int edit_threshold = (k == 19) ? 1 : pcfg.edit_dist_threshold;
                    if (k == 19)
                        tailored_clustering(edit_threshold, 1, cl1_sub, inv_sub, dec_size, rec_size, dc, uv, 0, 0, 0, win_len);
                    else
                        tailored_clustering(edit_threshold, 1, cl1_sub, inv_sub, dec_size, rec_size, dc, uv, edit_threshold, 0, 0, win_len);
                    for (int ii = 0; ii < dec_size; ii++) delete[] cl1_sub[ii]; delete[] cl1_sub;
                    for (int ii = 0; ii < rec_size; ii++) delete[] inv_sub[ii]; delete[] inv_sub;

                    std::vector<std::pair<int, int>> newly_added;
                    for (size_t ii = 0; ii < dc.size(); ++ii) {
                        if (dc[ii].size() < 2 || dc[ii][0] >= dec_size) continue;
                        int tol = cl1_oligo[dc[ii][0]];
                        for (size_t jj = 1; jj < dc[ii].size(); ++jj) {
                            int raw_idx = dc[ii][jj];
                            if (raw_idx < dec_size) continue;
                            int inv_lid = invalid_read[raw_idx - dec_size];
                            if (retired[inv_lid]) continue;
                            auto& cl = valid_cl[tol];
                            if (std::find(cl.begin(), cl.end(), inv_lid) == cl.end()) {
                                cl.push_back(inv_lid);
                                valid_cl_global[tol].push_back(L2G(inv_lid));
                                if (!mark[inv_lid]) { mark[inv_lid] = 1; selected.push_back(inv_lid); }
                                newly_added.push_back({inv_lid, tol});
                            }
                        }
                    }
                    n_reclustered2 += (long)newly_added.size();
                    sprintf(msg, "[R2] Edit-clustering added %d reads", (int)newly_added.size());
                    logger->info(msg);

                    std::unordered_set<int> moved_back_to_invalid;
                    if (flags.use_indel_correction) {
                        for (auto& na : newly_added) {
                            const int nlid = na.first, tol = na.second;
                            for (int cc = 0; cc <= k; ++cc) {
                                if (!decoded_ok2[cc]) continue;
                                if (cc >= (int)fix2[nlid].size()) break;
                                char ob = fix2[nlid][cc], db = dec2[cc][tol];
                                int ret = process_cluster_indel_correction(nlid, cc + 1, cc, tol, db, ob,
                                    trackers, fix2, phase_offset2, retired, stats2,
                                    L2G, r2_use, dec2.data(), decoded_ok2, pcfg,
                                    valid_cl, selected, mark, invalid_read,
                                    flags.use_high_error_retire, k, true, true);
                                if (ret == 0) {
                                    if (!retired[nlid]) moved_back_to_invalid.insert(nlid);
                                    break;
                                }
                            }
                        }
                    }
                    for (auto& na : newly_added) {
                        if (moved_back_to_invalid.count(na.first)) continue;
                        auto it = std::find(invalid_read.begin(), invalid_read.end(), na.first);
                        if (it != invalid_read.end()) invalid_read.erase(it);
                    }
                    failed_count2 = 0;

                    if (has_failed2) {
                        auto t_rt0 = sclock::now();
                        const int ok_before = count_frames_ok();
                        sync_from();
                        const std::vector<uint8_t> dec_before = decoded_ok2;
                        int retro_cnt = retry_failed_cycles(k, 0, N, rank, n_shortening, num_oligo,
                            all_index, save_idx, decoded_ok2, valid_cl, retired,
                            fix2, phase_offset2, dec2.data(), temp_message2.data(),
                            err_log, H, chks, iter, iter_bit, iter_frame, iter_check,
                            logger, MaxIteration, trackers, flags, pcfg, frame_ok2, true, &w_read);
                        {
                            bool any_failed = false;
                            for (int kk = 0; kk <= k; kk++) if (!decoded_ok2[kk]) { any_failed = true; break; }
                            if (rel_on && any_failed && cal_available()) {
                                sprintf(msg, "[CAL] R2 retro-decode at R2 cycle %d (%s)", k + 1, w_cal_desc().c_str());
                                logger->info(msg);
                                retro_cnt += retry_failed_cycles(k, 0, N, rank, n_shortening, num_oligo,
                                    all_index, save_idx, decoded_ok2, valid_cl, retired,
                                    fix2, phase_offset2, dec2.data(), temp_message2.data(),
                                    err_log, H, chks, iter, iter_bit, iter_frame, iter_check,
                                    logger, MaxIteration, trackers, flags, pcfg, frame_ok2, true, &w_cal);
                            }
                        }
                        sync_to();
                        t_r2_retro += wall_since(t_rt0);

                        has_failed2 = false;
                        for (int kk = 0; kk <= k; kk++) {
                            const int pp = pos_of(kk);
                            if (pp < index_half || !has_truth(pp)) continue;
                            if (decoded_ok[pp]) on_decoded(pp, k, "retro");
                            else has_failed2 = true;
                        }

                        const int ok_after = count_frames_ok();
                        if (ok_after > ok_before) {
                            zero_ber_stream_cnt += (ok_after - ok_before);
                            if (throughput_file.is_open()) {
                                double el = double(clock() - program_start) / CLOCKS_PER_SEC;
                                throughput_file << (r2_start + k + 1) << ","
                                                << std::fixed << std::setprecision(6) << el << ","
                                                << zero_ber_stream_cnt << ","
                                                << (el > 0.0 ? (double)zero_ber_stream_cnt / el : 0.0) << ","
                                                << 0 << "," << 0 << ","
                                                << wall_since(g_wall_start) << ","
                                                << ok_after << "\n";
                            }
                        }
                        sprintf(msg, "[R2] retro-decode at R2 cycle %d: %d frames, remaining=%d",
                                k + 1, retro_cnt, remaining);
                        logger->info(msg);

                        int r_start = -1;
                        for (int kk = 0; kk <= k; kk++)
                            if (!dec_before[kk] && decoded_ok2[kk]) { r_start = kk; break; }
                        if (flags.use_indel_correction && r_start >= 0) {
                            auto t_rk0 = sclock::now();
                            const long sub0 = stats2.n_corr_sub, del0 = stats2.n_corr_del, ins0 = stats2.n_corr_ins;
                            long n_rt = 0, n_rm = 0;
                            for (int ol = 0; ol < num_oligo; ++ol) {
                                if (valid_cl[ol].empty()) continue;
                                const std::vector<int> members = valid_cl[ol];
                                for (int lid : members) {
                                    if (retired[lid]) continue;
                                    trackers[lid].cleanup();
                                    n_rt++;
                                    for (int cc = r_start; cc <= k; ++cc) {
                                        if (!decoded_ok2[cc]) continue;
                                        if (cc >= (int)fix2[lid].size()) break;
                                        int ret = process_cluster_indel_correction(lid, cc + 1, cc, ol,
                                            dec2[cc][ol], fix2[lid][cc],
                                            trackers, fix2, phase_offset2, retired, stats2,
                                            L2G, r2_use, dec2.data(), decoded_ok2, pcfg,
                                            valid_cl, selected, mark, invalid_read,
                                            flags.use_high_error_retire, k, true, true);
                                        if (ret == 0) { n_rm++; break; }
                                    }
                                }
                            }
                            n_r2_retracked += n_rt;
                            sprintf(msg, "[R2] re-tracking after retro-decode at R2 cycle %d: R2 cycles %d-%d, "
                                         "%ld reads, sub=%ld del=%ld ins=%ld, removed=%ld (%.1f s)",
                                    k + 1, r_start + 1, k + 1, n_rt,
                                    stats2.n_corr_sub - sub0, stats2.n_corr_del - del0, stats2.n_corr_ins - ins0,
                                    n_rm, wall_since(t_rk0));
                            logger->info(msg);
                        }
                    }
                }
            }
            t_r2_recluster += wall_since(t_rc0);

            {
                long n_ret = 0, n_trk = 0;
                for (int lid = 0; lid < nobj; ++lid) {
                    if (retired[lid]) n_ret++;
                    else if (trackers[lid].active) n_trk++;
                }
                sprintf(msg, "[R2 cycle %d] selected=%zu, invalid=%zu, active=%zu, retired=%ld, tracking=%ld%s",
                        k + 1, selected.size(), invalid_read.size(), active_union.size(), n_ret, n_trk,
                        blind_now ? (", blind: kept " + std::to_string(n_blind_kept) + " pending-tracker reads").c_str() : "");
                logger->info(msg);
                sprintf(msg, "R2 cycle %d (CIF %d): %.2f sec (total elapsed: %.2f sec)",
                        k + 1, r2_start + k + 1, wall_since(t_cyc0), wall_since(g_wall_start));
                logger->info(msg);
            }

            if (remaining == 0 && all_recovered_k == -1) {
                all_recovered_k = k;
                sprintf(msg, "[R2] all R1-failed positions recovered at R2 cycle %d (CIF %d)%s",
                        k + 1, r2_start + k + 1,
                        k < r2_min_k ? "; continuing to the minimum R2 cycle" : "");
                logger->info(msg);
            }
            if (remaining == 0 && k >= r2_min_k) {
                stop_k = k;
                done_wall = wall_since(g_wall_start);
                sprintf(msg, "[R2] stopping at R2 cycle %d (CIF %d) (minimum R2 cycles: %d)",
                        k + 1, r2_start + k + 1, r2_min_k + 1);
                logger->info(msg);
                break;
            }
        }

        long n_timeout2 = 0;
        for (int lid = 0; lid < nobj; ++lid) if (!retired[lid] && trackers[lid].active) n_timeout2++;
        int frames_ok_total = 0;
        for (uint8_t f : frame_ok) frames_ok_total += f;
        int n_new_recovered = 0;
        for (int p = ncycles; p < n_pos; p++) if (was_target[p] && recovered_k[p] >= 0) n_new_recovered++;
        int r1_frames_ok_now = 0;
        for (int f = 0; f < NCW; f++) r1_frames_ok_now += frame_ok[f];

        {
            std::ofstream sf(output_prefix + "r2_summary_" + run_tag + ".csv");
            if (sf.is_open()) {
                sf << "savesuffix,rsn,seed,i7_expected,n_i7_checked,n_i7_match,n_i7_retired,"
                      "n_r1_failed_positions,n_not_read_in_r1,n_stop_targets,"
                      "n_stop_recovered,n_stop_remaining,all_stop_recovered,n_not_read_recovered,"
                      "r2_frames_decoded,r2_frames_ok_stream,"
                      "r1_failed_all_recovered_r2_cycle,stop_r2_cycle,stop_cif_cycle,last_r2_cycle,r1_frames_ok,r1_frames,frames_ok_total,frames_total,"
                      "n_r2_validate_checked,n_r2_validate_ejected,"
                      "n_r2_retracked,"
                      "n_reclustered_r2,n_corr_sub,n_corr_del,n_corr_ins,n_high_error_retired,n_high_error_kept,"
                      "n_timeout,t_basecall,t_track_llr,t_ldpc,t_recluster,t_retro,"
                      "t_r2_wall,done_wall_sec\n";
                sf << savesuffix << "," << rsn << "," << rand_seed << ","
                   << pcfg.i7_expected << ","
                   << n_i7_checked << "," << n_i7_match << "," << n_i7_retired << ","
                   << n_r1_failed << "," << n_new << "," << n_targets << ","
                   << (n_targets - remaining) << "," << remaining << "," << (remaining == 0 ? 1 : 0) << ","
                   << n_new_recovered << ","
                   << n_r2_dec_frames << "," << n_r2_dec_frames_ok << ","
                   << (all_recovered_k >= 0 ? all_recovered_k + 1 : (all_recovered_k == -2 ? 0 : -1)) << ","
                   << (stop_k >= 0 ? stop_k + 1 : -1) << "," << (stop_k >= 0 ? r2_start + stop_k + 1 : -1) << ","
                   << (last_k >= 0 ? last_k + 1 : -1) << ","
                   << r1_frames_ok_now << "," << NCW << "," << frames_ok_total << "," << NCW_total << ","
                   << n_r2_validate_checked << "," << n_r2_validate_ejected << ","
                   << n_r2_retracked << ","
                   << n_reclustered2 << ","
                   << stats2.n_corr_sub << "," << stats2.n_corr_del << "," << stats2.n_corr_ins << ","
                   << stats2.n_high_error_retired << "," << stats2.n_high_error_kept << ","
                   << n_timeout2 << ","
                   << std::fixed << std::setprecision(3)
                   << t_r2_basecall << "," << t_r2_track << "," << t_r2_ldpc << ","
                   << (t_r2_recluster - t_r2_retro) << "," << t_r2_retro << ","
                   << wall_since(t_r2_wall0) << "," << done_wall << "\n";
            }
        }
        sprintf(msg, "[R2] Summary: R1-failed recovered %d/%d, not-read-in-R1 recovered %d/%d, "
                     "R2 stream frames ok %ld/%ld, frames_ok=%d/%d, stop R2 cycle=%d",
                n_targets - remaining, n_targets, n_new_recovered, n_new,
                n_r2_dec_frames_ok, n_r2_dec_frames, frames_ok_total, NCW_total,
                stop_k >= 0 ? stop_k + 1 : -1);
        logger->info(msg);

        sprintf(msg, "Final (after R2): FER=%.6f, frame_err=%d/%d (R1 frames: %d/%d ok)",
                (double)(NCW_total - frames_ok_total) / NCW_total,
                NCW_total - frames_ok_total, NCW_total, r1_frames_ok_now, NCW);
        logger->info(msg);

        seg_r2.release();
        for (int a = r2_start; a < n_cif_total; a++) free_abs(a);
    }

    if (rel_on) {
        sprintf(msg, "[CAL] strengthened-LLR streaming retries: %ld frame decodes, %ld frames recovered",
                n_cal_tries, n_cal_frames_ok);
        logger->info(msg);
    }
    if (nframe > 0) {
        sprintf(msg, "Final (R1 streaming, first attempt): FER=%.6f, BER=%.6f, frame_err=%ld, bit_err=%ld",
                (double)frame_err / nframe, (double)bit_err / (nframe * (double)N), frame_err, bit_err);
        logger->info(msg);
    }

    free(received_LR1_filtered); free(received_LR2_filtered);
    for (i = 0; i < index_N; i++) free(dec_bit[i]); free(dec_bit);
    for (i = 0; i < n_pos; i++) free(dec_seq[i]); free(dec_seq);
    for (i = 0; i < N - n_shortening; i++) free(index_true[i]);
    free(index_temp); free(index_true);
    free(message1); free(message2);
    free(received_LR1); free(received_LR2);
    free(all_index); free(index_trueVal);
    free(bit_stream_trans1); free(bit_stream_trans2);
    free(chks); free(iter); free(save_idx);
    free(iter_bit); free(iter_frame); free(iter_check);
    mod2sparse_free(H);
    for (i = 0; i < NCW_total; i++) free(temp_message[i]); free(temp_message);
    if (bitSequences) { for (i = 0; i < nobj; i++) free(bitSequences[i]); free(bitSequences); }
    free(line_buf); free(index_punc);
    if (throughput_file.is_open()) throughput_file.close();

    delete[] sequence;
    for (int l = 0; l < n_cif_total; l++) {
        if (y[l]) delete[] y[l];
        if (yc[l]) delete[] yc[l];
        free_e(e[l]);
        if (xs[l]) delete[] xs[l];
        if (qs[l]) delete[] qs[l];
    }
    delete[] e0;
}

// =====================================================================================
// print_usage: command-line usage and every input parameter of DeCoBase.
//
// Run:   ./decobase -nc=151 -params=params.cfg -flags=flags.cfg -tile-config=tiles.cfg
//                   [-rsn=435000] [-seed=1004] [-set=KEY=VALUE ...]
//
// Command-line arguments
//   -nc=<int>            number of R1 sequencing cycles J (default 151)
//   -rsn=<int>           number of reads (clusters) sampled from all tiles (default 435000)
//   -seed=<int>          random seed for read sampling (default 1004)
//   -tile-config=<path>  tile list (required)
//   -params=<path>       algorithm / I-O parameters, KEY=VALUE per line (required)
//   -flags=<path>        feature switches, KEY=1|0 per line (required)
//   -set=KEY=VALUE       override one params.cfg entry (repeatable)
//   -h, --help           print this message
//
// tiles.cfg   one tile per line: lane,tile,<crosstalk file|auto>,<phasing file|auto>
//             crosstalk file: 16 numbers, row-major 4x4 matrix M (A,C,G,T); lines starting with # skipped
//             phasing file  : "p q" (phasing, prephasing); "auto" estimates M or p,q from cycles 1..INDEX_N/2
//
// flags.cfg  (1/0, true/false, on/off)
//   USE_MATRIX_CORRECTION      crosstalk correction Y' = M^-1 Y                         (1)
//   USE_PHASING_CORRECTION     phasing/prephasing correction with P^-1                  (1)
//   USE_INDEL_CORRECTION       streaming HMM indel tracking and correction              (1)
//   USE_EDIT_CLUSTERING        periodic edit-distance re-clustering                     (1)
//   USE_RELIABILITY_PRUNING    keep only reliable reads in large clusters               (1)
//   USE_FILTERED_LLR           LLR without reads under tracking in small clusters      (1)
//   USE_REDECODE               retro-decoding of failed frames                          (0)
//   USE_CHASTITY_FILTER        chastity filter on reads                                 (0)
//   USE_HIGH_ERROR_RETIRE      retire reads classified as high-error                    (1)
//   USE_TRACK_RELIABILITY_LLR  per-read LLR weight from tracking history                (0)
//
// params.cfg (default)
//   streaming HMM / aligner
//     HMM_TRANS_PROB 0.03      emission error eps of the profile HMM
//     HMM_GAP_OPEN -3.0        log P(M->I) = log P(M->D)
//     HMM_GAP_EXTEND -0.5      log P(I->I) = log P(D->D)
//     PHASE1_WINDOW 10         first decision window w
//     PHASE1_THRESHOLD 5.0     margin of M over I/D for TRACK_NORM
//     PHASE2_WINDOW 5          stability window
//     PHASE2_RATIO1 0.75       uptrend ratio for INS/DEL
//     PHASE2_RATIO2 0.8        uptrend ratio for NORMAL
//     EARLY_MARGIN 9.5         early decision margin over the mean of the other states
//     ALIGN_MAX_LEN 15         TEMP window before extension
//     EXTENT_NUM 1             max window extensions before CONTAMINATED
//     DECISION_CYCLE 5         consecutive cycles to confirm a decision
//   clustering / pruning
//     TARGET_CLUSTER_SIZE 5, PRUNING_PERIOD 20, EDIT_DIST_THRESHOLD 2, EDIT_PERIOD 20
//     SMALL_CLUSTER_SIZE 5, CHASTITY_PURE_BASES 16
//   LDPC code / dataset (must match PCHK_PATH and INDEX_PATH)
//     INDEX_N 32               index bits (index cycles = INDEX_N/2; also the M, p, q estimation window)
//     INDEX_K 17               index bits without CRC (CRC length = INDEX_N - INDEX_K)
//     N_PUNCTURING 1249, RANK 10107, N_SHORTENING 479, NUM_OLIGO 72000
//     MAX_ITER 100             max BP iterations
//   LLR
//     ERR_PROB 0.04            epsilon in LLR = (k0 - k1) log10((1-eps)/eps)
//   index read + R2 (R2_ENABLE 0 keeps R1-only behaviour)
//     R2_ENABLE 0, I7_INDEX_CYCLES 6, R2_CYCLES 151, OLIGO_LEN 152, I7_EXPECTED ATCACG
//   read-reliability weights (USE_TRACK_RELIABILITY_LLR)
//     REL_CLEAN_WINDOW 20, REL_CLEAN_SCALE 1.3, REL_CAL_IN_FILTERED 0
//   files
//     PCHK_PATH        LDPC parity-check matrix, Neal .pchk (required)
//     MESSAGE_PATH     true message bits, evaluation only (required)
//     INDEX_PATH       oligo index table (required)
//     INDEX_PUNC_PATH  punctured oligo indices (required)
//     INTENSITY_ROOT   folder with L00<lane>/C<cycle>.1/s_<lane>_<tile>.cif (required)
//     OUTPUT_PREFIX    output folder/prefix for throughput_*.csv and summary_*.csv (required)
//     SAVESUFFIX       tag added to output file names
// =====================================================================================
static void print_usage()
{
    printf("Usage: decobase -params=<params.cfg> -flags=<flags.cfg> -tile-config=<tiles.cfg>\n"
           "                [-nc=<cycles>] [-rsn=<reads>] [-seed=<seed>]\n"
           "                [-set=KEY=VALUE ...] [-h]\n"
           "\n"
           "  -nc=<int>            R1 cycles (default 151)\n"
           "  -rsn=<int>           sampled reads over all tiles (default 435000)\n"
           "  -seed=<int>          sampling seed (default 1004)\n"
           "  -tile-config=<path>  lane,tile,<crosstalk|auto>,<phasing|auto> per line (required)\n"
           "  -params=<path>       KEY=VALUE parameters (required)\n"
           "  -flags=<path>        KEY=1|0 feature switches (required)\n"
           "  -set=KEY=VALUE       override one params.cfg entry (repeatable)\n"
           "\n"
           "flags.cfg : USE_MATRIX_CORRECTION USE_PHASING_CORRECTION USE_INDEL_CORRECTION\n"
           "            USE_EDIT_CLUSTERING USE_RELIABILITY_PRUNING USE_FILTERED_LLR USE_REDECODE\n"
           "            USE_CHASTITY_FILTER USE_HIGH_ERROR_RETIRE USE_TRACK_RELIABILITY_LLR\n"
           "params.cfg: HMM_* PHASE1_* PHASE2_* EARLY_MARGIN ALIGN_MAX_LEN EXTENT_NUM DECISION_CYCLE\n"
           "            TARGET_CLUSTER_SIZE PRUNING_PERIOD\n"
           "            EDIT_DIST_THRESHOLD EDIT_PERIOD SMALL_CLUSTER_SIZE\n"
           "            INDEX_N INDEX_K N_PUNCTURING RANK N_SHORTENING NUM_OLIGO MAX_ITER\n"
           "            CHASTITY_PURE_BASES ERR_PROB REL_CLEAN_WINDOW REL_CLEAN_SCALE REL_CAL_IN_FILTERED\n"
           "            R2_ENABLE I7_INDEX_CYCLES R2_CYCLES OLIGO_LEN I7_EXPECTED\n"
           "            PCHK_PATH MESSAGE_PATH INDEX_PATH INDEX_PUNC_PATH INTENSITY_ROOT\n"
           "            OUTPUT_PREFIX SAVESUFFIX\n");
}

int main(int argc, char *argv[])
{
    clock_t start = clock();
    g_wall_start = sclock::now();
    std::string params_cfg_path;
    std::string tile_cfg_path;
    std::string flags_cfg_path;
    int ncycles    = 151;
    int sampledNum = 435000;
    int rand_seed  = 1004;
    char tmp_filename[FILENAME_MAX] = "";
    std::vector<std::string> param_overrides;

    for (int i = 1; i < argc; i++) {
        if (argv[i][0] != '-') continue;
        if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) { print_usage(); exit(0); }
        if (sscanf(argv[i], "-nc=%i",          &ncycles)    == 1) continue;
        if (sscanf(argv[i], "-rsn=%i",         &sampledNum) == 1) continue;
        if (sscanf(argv[i], "-seed=%i",        &rand_seed)  == 1) continue;
        if (sscanf(argv[i], "-tile-config=%s", tmp_filename) == 1) { tile_cfg_path  = tmp_filename; continue; }
        if (sscanf(argv[i], "-flags=%s",       tmp_filename) == 1) { flags_cfg_path = tmp_filename; continue; }
        if (sscanf(argv[i], "-params=%s", tmp_filename) == 1) { params_cfg_path  = tmp_filename; continue; }
        if (strncmp(argv[i], "-set=", 5) == 0) { param_overrides.push_back(argv[i] + 5); continue; }
    }

    if (ncycles == 0) {
        print_usage();
        exit(0);
    }
    if (params_cfg_path.empty() || flags_cfg_path.empty() || tile_cfg_path.empty()) {
        fprintf(stderr, "Error: -params, -flags and -tile-config are required.\n\n");
        print_usage();
        exit(1);
    }

    pconfig pcfg = load_params_config(params_cfg_path);

    for (const std::string& kv : param_overrides) {
        const size_t eq = kv.find('=');
        if (eq == std::string::npos || eq == 0) {
            printf("[ParamConfig] bad override '%s' (use -set=KEY=VALUE), skipping.\n", kv.c_str());
            continue;
        }
        const std::string key = kv.substr(0, eq), val = kv.substr(eq + 1);
        if (apply_param(pcfg, key.c_str(), val.c_str()))
            printf("[ParamConfig] override %s=%s\n", key.c_str(), val.c_str());
        else
            printf("[ParamConfig] override: unknown key '%s', skipping.\n", key.c_str());
    }

    {
        const std::pair<const char*, const std::string*> req[] = {
            {"PCHK_PATH", &pcfg.pchk_path}, {"MESSAGE_PATH", &pcfg.message_path},
            {"INDEX_PATH", &pcfg.index_path}, {"INDEX_PUNC_PATH", &pcfg.index_punc_path},
            {"INTENSITY_ROOT", &pcfg.intensity_root}, {"OUTPUT_PREFIX", &pcfg.output_prefix}};
        bool miss = false;
        for (const auto& r : req)
            if (r.second->empty()) { fprintf(stderr, "Error: %s is not set in %s\n", r.first, params_cfg_path.c_str()); miss = true; }
        if (miss) exit(1);
    }

    logbook* logger = new logbook();
    char msg[512];
    logger->info("Multi-tile per-cycle CIF mode");
    sprintf(msg, "Config: %s, ncycles=%d, rsn=%d, seed=%d",
            tile_cfg_path.c_str(), ncycles, sampledNum, rand_seed);
    logger->info(msg);

    std::vector<tile> tiles = read_tiles(tile_cfg_path, pcfg.intensity_root);
    sprintf(msg, "Loaded %d tiles from config", (int)tiles.size());
    logger->info(msg);

    int ncol = bcfg::nb;

    fflags flags = load_feature_flags(flags_cfg_path);

    init1(tiles);

    pcfg.log(logger);
    flags.log(logger);

    call(tiles, ncycles, ncol, logger, pcfg.savesuffix, pcfg.output_prefix,
         sampledNum, rand_seed, start, flags, pcfg);

    free_tiles(tiles);
    delete logger;

    clock_t end = clock();
    fprintf(stderr, "Total time: %.2f sec\n", double(end - start) / CLOCKS_PER_SEC);

    return 0;
}
