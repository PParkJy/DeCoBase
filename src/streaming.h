#pragma once

#include <cstdint>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include "main.h"

struct aln {
    std::string ref_alignment;
    std::string read_alignment;
    int i = 0;
    int j = 0;
    int score = 0;
    int id = 0;
    enum gap { NONE, INS, DEL } gs = NONE;
};

enum class vstate { MATCH, INSERTION, DELETION };

struct dpp {
    static constexpr uint8_t EMPTY = 0xFF;
    static constexpr uint8_t BEGIN = 3;
    static constexpr uint8_t START = 4;
    uint8_t s[3] = {EMPTY, EMPTY, EMPTY};
};

struct dps {
    double v[3] = {-std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity()};
};

struct drec {
    std::vector<double> prev9;
    std::vector<int> MM, MI, MD, IM, II, ID, DM, DI, DD;
    std::vector<double> cur_MM, cur_II, cur_DD, cur_IM, cur_DM;
};

enum class rflag { TRACK, NORMAL, DEL, INS, TEMP, TRACK_DEL, TRACK_INS, TRACK_NORM, CONT };

static inline const char* flag_name(rflag f) {
    switch (f) {
        case rflag::TRACK:        return "track";
        case rflag::NORMAL:       return "normal";
        case rflag::DEL:          return "del";
        case rflag::INS:          return "ins";
        case rflag::TEMP:         return "temp";
        case rflag::TRACK_DEL:    return "track_del";
        case rflag::TRACK_INS:    return "track_ins";
        case rflag::TRACK_NORM:   return "track_norm";
        case rflag::CONT:         return "contaminated";
    }
    return "?";
}

struct bucket {
    std::vector<double> scores;
    double max = -std::numeric_limits<double>::infinity();
    double lse = -std::numeric_limits<double>::infinity();
    size_t n = 0;
};

struct insplit {
    bucket fromM, fromI, fromD, fromBEGIN;
};

struct stepsplit {
    insplit M, I, D;
};

class hmm {
private:
    std::string seq1;
    std::string seq2;

    int w  = 10;
    double margin_norm = 5.0;

    int    SW         = 5;
    double mono_th    = 0.6;
    double mm_mono_th = 0.8;

    double early_margin = 9.5;
    double window_ext   = 15.0;
    int    n_ext        = 1;
    int confirm_cycles  = 5;

    int consec_del  = 0;
    int consec_ins  = 0;
    int consec_norm = 0;

    int  n_extensions       = 0;

    double eps_emission = 0.1;
    double log_MI = -3.0;
    double log_II = -0.5;

    std::vector<std::vector<dpp>> dp_prev;
    std::vector<dps> sc_row[2], sc_col[2];
    int dp_n = 0;

    bool   dp_has  (int i, int j, int s) const { return dp_prev[i][j].s[s] != dpp::EMPTY; }
    double dp_score(int i, int j, int s) const {
        return (i >= dp_n - 1) ? sc_row[i - (dp_n - 1)][j].v[s]
                               : sc_col[j - (dp_n - 1)][i].v[s];
    }
    void   dp_set  (int i, int j, int s, double score, uint8_t code);
    void   dp_init();

    int diverge_index;
    int align_cycle;
    int last_i = 0, last_j = 0;

    int L_profile;
    int alphabet_size;
    std::vector<char> alphabet;
    std::unordered_map<char, int> alpha2idx;

    std::vector<std::vector<std::vector<double>>> log_t;
    std::vector<std::vector<double>> log_eM;
    std::vector<std::vector<double>> log_eI;
    std::vector<double> log_q;
    drec beststep_delta;

    bool has_begin_to_M1, has_begin_to_D1, has_begin_to_I1;
    double log_t_begin_M1, log_t_begin_D1, log_t_begin_I1;

    static inline double neg_inf() { return -std::numeric_limits<double>::infinity(); }

    double transition_log(vstate from, vstate to, int j);
    double emit_log(vstate state, int j, char x);
    void traceback(int i, int j, int state, std::string& ref_align, std::string& read_align);
    int alpha_index(char x) const;
    void dp_extend(int i_new, int j_new);

public:
    rflag rt_flag      = rflag::TRACK;

    hmm();

    void set_alphabet(const std::vector<char>& alpha);
    void set_profile_length(int L);
    void set_transition_log(int from, int to, int j, double logprob);
    void set_emission_log_M(int j, int a_idx, double logprob);
    void set_emission_log_I(int j, int a_idx, double logprob);
    void set_background_log(int a_idx, double logprob);
    void set_begin_transitions(double logp_begin_to_M1, double logp_begin_to_D1, double logp_begin_to_I1);

    void set_hmm_params(double eps, double lMI, double lII_lDD) {
        eps_emission = eps;
        log_MI       = lMI;
        log_II       = lII_lDD;
    }
    void set_phase1(int pw, double m) {
        w = pw;
        margin_norm = m;
    }
    void set_phase2(int sw, double mono, double mm_mono) {
        SW         = sw;
        mono_th    = mono;
        mm_mono_th = mm_mono;
    }
    void set_params(double em, double we, int ne, int cc) {
        early_margin   = em;
        window_ext     = we;
        n_ext          = ne;
        confirm_cycles = cc;
    }


    void add_bases(char ref_base, char read_base, int ref_cycle);
    void add_bases_masked(char ref_base, char read_base, bool ref_known, int ref_cycle);
    aln get_best_path();

    stepsplit incoming_split_at_current(int topN = -1);
    void collect_incoming_split(int i, int j, vstate to, insplit& out, int topN = -1);
    void update_incoming_deltas(const stepsplit& si);
    void update_realtime_flag();
};

extern std::vector<uint16_t>* g_rel_sub;
extern std::vector<float>* g_rel_rd_mm;
extern std::vector<float>* g_rel_rd_nn;
extern std::vector<long>* g_rel_last_mis;
constexpr long REL_NEVER = -1000000000L;

inline void rel_count_sub(int lid) {
    if (g_rel_sub && (*g_rel_sub)[lid] < 65535) (*g_rel_sub)[lid]++;
}

inline void rel_reset_read(int lid) {
    if (g_rel_rd_mm) { (*g_rel_rd_mm)[lid] = 0.0f; (*g_rel_rd_nn)[lid] = 0.0f; }
    if (g_rel_last_mis) (*g_rel_last_mis)[lid] = REL_NEVER;
}

enum rstate {
    NORMAL,
    TRACK_INS,
    TRACK_DEL,
    HOLD_INS,
    HOLD_DEL,
    CONTAMINATED,
    TOBE
};

inline void safe_sequence_insert(std::vector<char>& sequence, int pos, char base) {
    if (pos >= 0 && pos <= static_cast<int>(sequence.size()))
        sequence.insert(sequence.begin() + pos, base);
}

inline void safe_sequence_erase(std::vector<char>& sequence, int pos) {
    if (pos >= 0 && pos < static_cast<int>(sequence.size()))
        sequence.erase(sequence.begin() + pos);
}

inline bool is_base_mismatch(char decoded, char observed) {
    return decoded != observed && decoded != 'N' && observed != 'N';
}

struct itrack {
    bool active = false;
    int first_mismatch_cycle = -1;
    int mis_num = 0;

    std::unique_ptr<hmm> aligner;
    rstate current_state = NORMAL;
    bool classification_final = false;
    int classification_cycle = -1;
    bool suspicious = false;

    itrack() = default;

    void cleanup() {
        active = false;
        suspicious = false;
        aligner.reset();
        first_mismatch_cycle = -1;
        current_state = NORMAL;
        classification_final = false;
        classification_cycle = -1;
    }

    void start_tracking(int cycle, const pconfig& pcfg) {
        active = true;
        first_mismatch_cycle = cycle;
        classification_final = false;
        aligner = std::make_unique<hmm>();
        aligner->set_hmm_params(pcfg.hmm_trans_prob, pcfg.hmm_gap_open, pcfg.hmm_gap_extend);
        aligner->set_phase1(pcfg.phase1_window, pcfg.phase1_threshold);
        aligner->set_phase2(pcfg.phase2_window, pcfg.phase2_ratio1, pcfg.phase2_ratio2);
        aligner->set_params(pcfg.early_margin, pcfg.align_max_len, pcfg.extent_num, pcfg.decision_cycle);
    }

    void add_observation(char decoded, char observed, int cycle) {
        if (!active) return;
        if (decoded == 'N')
            aligner->add_bases_masked(decoded, observed, decoded != 'N', cycle);
        else
            aligner->add_bases(decoded, observed, cycle);
        auto inc = aligner->incoming_split_at_current(-1);
        aligner->update_incoming_deltas(inc);
        aligner->update_realtime_flag();

        const rflag f = aligner->rt_flag;

        if (f == rflag::NORMAL) {
            classification_final = true;
            current_state = NORMAL;
            classification_cycle = cycle;
        }
        else if (f == rflag::INS) {
            classification_final = true;
            current_state = HOLD_INS;
            classification_cycle = cycle;
        }
        else if (f == rflag::DEL) {
            classification_final = true;
            current_state = HOLD_DEL;
            classification_cycle = cycle;
        }
        else if (f == rflag::CONT) {
            classification_final = true;
            current_state = CONTAMINATED;
            classification_cycle = cycle;
        }
        else if (f == rflag::TRACK_DEL) {
            suspicious = true;
            classification_final = false;
            current_state = TRACK_DEL;
        }
        else if (f == rflag::TRACK_INS) {
            suspicious = true;
            classification_final = false;
            current_state = TRACK_INS;
        }
        else if (f == rflag::TRACK_NORM) {
            suspicious = false;
            classification_final = false;
            current_state = NORMAL;
        }
    }
};

struct cstats {
    struct sstats { int count = 0; };
    sstats normal_stats, hold_ins_stats, hold_del_stats, contaminated_stats;
    int total_reads = 0, reads_with_mismatch = 0;

    long n_corr_sub = 0, n_corr_del = 0, n_corr_ins = 0;
    long n_high_error_retired = 0, n_high_error_kept = 0, n_timeout = 0;
    void record_classification(const itrack& tracker) {
        total_reads++;
        if (tracker.first_mismatch_cycle != -1) reads_with_mismatch++;
    }
};


int window_edit_distance(const std::vector<char>& a, const std::vector<char>& b, int limit);

bool apply_indel_correction_with_reset(int cluster_idx, const aln& correction_path,
                                       int start_cycle,
                                       std::vector<std::vector<char>>& fix_sequences,
                                       std::vector<int>& phase_offset, int ncycles,
                                       std::vector<itrack>& trackers,
                                       const std::function<int(int)>& L2G,
                                       int* out_ins = nullptr, int* out_del = nullptr);

int process_cluster_indel_correction(int target_cl, int cycle, int ref_cycle, int ol,
                                     char decoded_base, char observed_base,
                                     std::vector<itrack>& trackers,
                                     std::vector<std::vector<char>>& fix_sequences,
                                     std::vector<int>& phase_offset,
                                     std::vector<uint8_t>& retired,
                                     cstats& stats,
                                     const std::function<int(int)>& L2G,
                                     int ncycles,
                                     char** dec_seq,
                                     const std::vector<uint8_t>& decoded_ok,
                                     const pconfig& pcfg,
                                     std::vector<std::vector<int>>& valid_cl,
                                     std::vector<int>& selected,
                                     std::vector<char>& mark,
                                     std::vector<int>& invalid_read,
                                     bool retire_high,
                                     int now_cycle,
                                     bool is_replay,
                                     bool direct_index = false);
