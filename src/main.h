#pragma once

#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using namespace std;

class logbook {
public:
    void info(const char m[]) { cout << m << std::endl; }
};

struct fflags {
    bool use_matrix_correction   = true;
    bool use_phasing_correction  = true;
    bool use_indel_correction    = true;
    bool use_edit_clustering     = true;
    bool use_reliability_pruning = true;
    bool use_filtered_llr        = true;
    bool use_redecode            = false;
    bool use_chastity_filter     = false;
    bool use_high_error_retire   = true;
    bool use_track_reliability_llr = false;

    void log(logbook* logger) const {
        char msg[256];
        logger->info("========== Feature Flags ==========");
        snprintf(msg, sizeof(msg), "  USE_MATRIX_CORRECTION    : %s", use_matrix_correction   ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_PHASING_CORRECTION   : %s", use_phasing_correction  ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_INDEL_CORRECTION     : %s", use_indel_correction    ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_EDIT_CLUSTERING      : %s", use_edit_clustering     ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_RELIABILITY_PRUNING  : %s", use_reliability_pruning ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_FILTERED_LLR         : %s", use_filtered_llr        ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_REDECODE             : %s", use_redecode            ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_CHASTITY_FILTER      : %s", use_chastity_filter     ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_HIGH_ERROR_RETIRE    : %s", use_high_error_retire   ? "ON" : "OFF"); logger->info(msg);
        snprintf(msg, sizeof(msg), "  USE_TRACK_RELIABILITY_LLR: %s", use_track_reliability_llr ? "ON" : "OFF"); logger->info(msg);
        logger->info("===================================");
    }
};

struct pconfig {
    double hmm_trans_prob    = 0.03;
    double hmm_gap_open      = -3.0;
    double hmm_gap_extend    = -0.5;

    int    phase1_window     = 10;
    double phase1_threshold  = 5.0;

    int    phase2_window     = 5;
    double phase2_ratio1     = 0.75;
    double phase2_ratio2     = 0.8;

    double early_margin       = 9.5;
    int    align_max_len     = 15;
    int    extent_num        = 1;
    int    decision_cycle    = 5;

    int    target_cluster_size        = 5;
    double high_reliability_threshold = 0.8;
    int    pruning_period             = 20;

    double low_reliability_threshold  = 1.0;
    int    edit_dist_threshold        = 2;
    int    edit_period                = 19;

    int    small_cluster_size         = 5;

    int    chastity_pure_bases        = 16;

    int         r2_enable          = 0;
    int         i7_index_cycles    = 6;
    int         r2_cycles          = 151;
    int         oligo_len          = 152;
    std::string i7_expected        = "ATCACG";

    double      err_prob           = 0.04;

    int         llr_natural_log    = 0;

    double      rel_decay          = 0.97;
    double      rel_prior          = 2000;
    double      rel_min_obs        = 20000;
    int         rel_tentative      = 1;

    int         rel_tent_mask_zero = 1;

    double      rel_cal_p_floor    = 0.005;
    int         rel_per_read       = 1;
    double      rel_read_prior     = 200;
    int         rel_weight_mode    = 3;

    int         rel_clean_window   = 20;
    double      rel_clean_scale    = 1.3;
    int         rel_cal_in_filtered = 0;

    int    index_n      = 32;
    int    index_k      = 17;
    int    n_punc       = 1249;
    int    rank         = 10107;
    int    n_short      = 479;
    int    num_oligo    = 72000;
    int    max_iter     = 100;

    std::string pchk_path        = "";
    std::string message_path     = "";
    std::string index_path       = "";
    std::string index_punc_path  = "";

    std::string intensity_root   = "";
    std::string output_prefix    = "";
    std::string savesuffix       = "";

    void log(logbook* logger) const {
        char msg[1024];
        logger->info("========== Algorithm Config ==========");
        logger->info("  [HMM]");
        snprintf(msg, sizeof(msg), "    hmm_trans_prob   : %.4f", hmm_trans_prob);  logger->info(msg);
        snprintf(msg, sizeof(msg), "    hmm_gap_open     : %.4f", hmm_gap_open);    logger->info(msg);
        snprintf(msg, sizeof(msg), "    hmm_gap_extend   : %.4f", hmm_gap_extend);  logger->info(msg);
        logger->info("  [Phase1]");
        snprintf(msg, sizeof(msg), "    phase1_window    : %d",   phase1_window);   logger->info(msg);
        snprintf(msg, sizeof(msg), "    phase1_threshold : %.4f", phase1_threshold);logger->info(msg);
        logger->info("  [Phase2]");
        snprintf(msg, sizeof(msg), "    phase2_window    : %d",   phase2_window);   logger->info(msg);
        snprintf(msg, sizeof(msg), "    phase2_ratio1    : %.4f", phase2_ratio1);   logger->info(msg);
        snprintf(msg, sizeof(msg), "    phase2_ratio2    : %.4f", phase2_ratio2);   logger->info(msg);
        logger->info("  [Aligner]");
        snprintf(msg, sizeof(msg), "    early_margin     : %.4f", early_margin);    logger->info(msg);
        snprintf(msg, sizeof(msg), "    align_max_len    : %d",   align_max_len);   logger->info(msg);
        snprintf(msg, sizeof(msg), "    extent_num       : %d",   extent_num);      logger->info(msg);
        snprintf(msg, sizeof(msg), "    decision_cycle   : %d",   decision_cycle);  logger->info(msg);
        logger->info("  [Reliability Pruning]");
        snprintf(msg, sizeof(msg), "    target_cluster_size        : %d",   target_cluster_size);        logger->info(msg);
        snprintf(msg, sizeof(msg), "    high_reliability_threshold : %.4f", high_reliability_threshold); logger->info(msg);
        snprintf(msg, sizeof(msg), "    pruning_period             : %d",   pruning_period);             logger->info(msg);
        logger->info("  [Edit Clustering]");
        snprintf(msg, sizeof(msg), "    low_reliability_threshold  : %.4f", low_reliability_threshold);  logger->info(msg);
        snprintf(msg, sizeof(msg), "    edit_dist_threshold        : %d",   edit_dist_threshold);        logger->info(msg);
        snprintf(msg, sizeof(msg), "    edit_period                : %d",   edit_period);               logger->info(msg);
        logger->info("  [Filtered LLR]");
        snprintf(msg, sizeof(msg), "    small_cluster_size   : %d", small_cluster_size);   logger->info(msg);
        logger->info("  [Chastity Filter]");
        snprintf(msg, sizeof(msg), "    chastity_pure_bases  : %d", chastity_pure_bases);  logger->info(msg);
        logger->info("  [R2]");
        snprintf(msg, sizeof(msg), "    r2_enable            : %d", r2_enable);          logger->info(msg);
        snprintf(msg, sizeof(msg), "    i7_index_cycles      : %d", i7_index_cycles);    logger->info(msg);
        snprintf(msg, sizeof(msg), "    r2_cycles            : %d", r2_cycles);          logger->info(msg);
        snprintf(msg, sizeof(msg), "    oligo_len            : %d", oligo_len);          logger->info(msg);
        snprintf(msg, sizeof(msg), "    i7_expected          : %s", i7_expected.c_str()); logger->info(msg);
        snprintf(msg, sizeof(msg), "    err_prob             : %.4f", err_prob); logger->info(msg);
        snprintf(msg, sizeof(msg), "    llr_natural_log      : %d (%s)", llr_natural_log, llr_natural_log ? "ln" : "log10"); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_decay/prior/min  : %.3f / %.0f / %.0f", rel_decay, rel_prior, rel_min_obs); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_tentative        : %d (mask zero-LLR oligos: %d)", rel_tentative, rel_tent_mask_zero); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_cal_p_floor      : %.4f", rel_cal_p_floor); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_per_read         : %d (read prior %.0f bits)", rel_per_read, rel_read_prior); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_cal_in_filtered  : %d", rel_cal_in_filtered); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_weight_mode      : %d (%s)", rel_weight_mode,
                 rel_weight_mode == 0 ? "both" : rel_weight_mode == 1 ? "strengthen only" :
                 rel_weight_mode == 2 ? "weaken only" : "clean-fixed"); logger->info(msg);
        snprintf(msg, sizeof(msg), "    rel_clean (mode 3)   : window %d, scale %.3f", rel_clean_window, rel_clean_scale); logger->info(msg);
        logger->info("  [Dataset Paths]");
        snprintf(msg, sizeof(msg), "    pchk_path        : %s", pchk_path.c_str());       logger->info(msg);
        snprintf(msg, sizeof(msg), "    message_path     : %s", message_path.c_str());    logger->info(msg);
        snprintf(msg, sizeof(msg), "    index_path       : %s", index_path.c_str());      logger->info(msg);
        snprintf(msg, sizeof(msg), "    index_punc_path  : %s", index_punc_path.c_str()); logger->info(msg);
        logger->info("  [Code]");
        snprintf(msg, sizeof(msg), "    index_n / index_k    : %d / %d", index_n, index_k); logger->info(msg);
        snprintf(msg, sizeof(msg), "    n_punc / n_short     : %d / %d", n_punc, n_short);  logger->info(msg);
        snprintf(msg, sizeof(msg), "    rank / num_oligo     : %d / %d", rank, num_oligo);  logger->info(msg);
        snprintf(msg, sizeof(msg), "    max_iter             : %d", max_iter);              logger->info(msg);
        logger->info("  [I/O Paths]");
        snprintf(msg, sizeof(msg), "    intensity_root   : %s", intensity_root.c_str());  logger->info(msg);
        snprintf(msg, sizeof(msg), "    output_prefix    : %s", output_prefix.c_str());   logger->info(msg);
        snprintf(msg, sizeof(msg), "    savesuffix       : %s", savesuffix.c_str());      logger->info(msg);
        logger->info("======================================");
    }
};

inline bool apply_param(pconfig& cfg, const char* k, const char* val) {
    if      (strcmp(k, "HMM_TRANS_PROB")            == 0) cfg.hmm_trans_prob            = atof(val);
    else if (strcmp(k, "HMM_GAP_OPEN")              == 0) cfg.hmm_gap_open              = atof(val);
    else if (strcmp(k, "HMM_GAP_EXTEND")            == 0) cfg.hmm_gap_extend            = atof(val);
    else if (strcmp(k, "PHASE1_WINDOW")              == 0) cfg.phase1_window             = atoi(val);
    else if (strcmp(k, "PHASE1_THRESHOLD")           == 0) cfg.phase1_threshold          = atof(val);
    else if (strcmp(k, "PHASE2_WINDOW")              == 0) cfg.phase2_window             = atoi(val);
    else if (strcmp(k, "PHASE2_RATIO1")              == 0) cfg.phase2_ratio1             = atof(val);
    else if (strcmp(k, "PHASE2_RATIO2")              == 0) cfg.phase2_ratio2             = atof(val);
    else if (strcmp(k, "EARLY_MARGIN")               == 0) cfg.early_margin              = atof(val);
    else if (strcmp(k, "ALIGN_MAX_LEN")              == 0) cfg.align_max_len             = atoi(val);
    else if (strcmp(k, "EXTENT_NUM")                 == 0) cfg.extent_num               = atoi(val);
    else if (strcmp(k, "DECISION_CYCLE")             == 0) cfg.decision_cycle            = atoi(val);
    else if (strcmp(k, "TARGET_CLUSTER_SIZE")        == 0) cfg.target_cluster_size       = atoi(val);
    else if (strcmp(k, "HIGH_RELIABILITY_THRESHOLD") == 0) cfg.high_reliability_threshold= atof(val);
    else if (strcmp(k, "PRUNING_PERIOD")             == 0) cfg.pruning_period            = atoi(val);
    else if (strcmp(k, "LOW_RELIABILITY_THRESHOLD")  == 0) cfg.low_reliability_threshold = atof(val);
    else if (strcmp(k, "EDIT_DIST_THRESHOLD")        == 0) cfg.edit_dist_threshold       = atoi(val);
    else if (strcmp(k, "EDIT_PERIOD")                == 0) cfg.edit_period               = atoi(val);
    else if (strcmp(k, "INDEX_N")                    == 0) cfg.index_n                   = atoi(val);
    else if (strcmp(k, "INDEX_K")                    == 0) cfg.index_k                   = atoi(val);
    else if (strcmp(k, "N_PUNCTURING")               == 0) cfg.n_punc                    = atoi(val);
    else if (strcmp(k, "RANK")                       == 0) cfg.rank                      = atoi(val);
    else if (strcmp(k, "N_SHORTENING")               == 0) cfg.n_short                   = atoi(val);
    else if (strcmp(k, "NUM_OLIGO")                  == 0) cfg.num_oligo                 = atoi(val);
    else if (strcmp(k, "MAX_ITER")                   == 0) cfg.max_iter                  = atoi(val);
    else if (strcmp(k, "SMALL_CLUSTER_SIZE")         == 0) cfg.small_cluster_size        = atoi(val);
    else if (strcmp(k, "CHASTITY_PURE_BASES")        == 0) cfg.chastity_pure_bases       = atoi(val);
    else if (strcmp(k, "R2_ENABLE")                  == 0) cfg.r2_enable                 = atoi(val);
    else if (strcmp(k, "I7_INDEX_CYCLES")            == 0) cfg.i7_index_cycles           = atoi(val);
    else if (strcmp(k, "R2_CYCLES")                  == 0) cfg.r2_cycles                 = atoi(val);
    else if (strcmp(k, "OLIGO_LEN")                  == 0) cfg.oligo_len                 = atoi(val);
    else if (strcmp(k, "I7_EXPECTED")                == 0) cfg.i7_expected               = val;
    else if (strcmp(k, "ERR_PROB")                   == 0) cfg.err_prob                  = atof(val);
    else if (strcmp(k, "LLR_NATURAL_LOG")            == 0) cfg.llr_natural_log           = atoi(val);
    else if (strcmp(k, "REL_DECAY")                  == 0) cfg.rel_decay                 = atof(val);
    else if (strcmp(k, "REL_PRIOR")                  == 0) cfg.rel_prior                 = atof(val);
    else if (strcmp(k, "REL_MIN_OBS")                == 0) cfg.rel_min_obs               = atof(val);
    else if (strcmp(k, "REL_TENTATIVE")              == 0) cfg.rel_tentative             = atoi(val);
    else if (strcmp(k, "REL_TENT_MASK_ZERO")         == 0) cfg.rel_tent_mask_zero        = atoi(val);
    else if (strcmp(k, "REL_CAL_P_FLOOR")            == 0) cfg.rel_cal_p_floor           = atof(val);
    else if (strcmp(k, "REL_PER_READ")               == 0) cfg.rel_per_read              = atoi(val);
    else if (strcmp(k, "REL_READ_PRIOR")             == 0) cfg.rel_read_prior            = atof(val);
    else if (strcmp(k, "REL_CAL_IN_FILTERED")        == 0) cfg.rel_cal_in_filtered       = atoi(val);
    else if (strcmp(k, "REL_WEIGHT_MODE")            == 0) cfg.rel_weight_mode           = atoi(val);
    else if (strcmp(k, "REL_CLEAN_WINDOW")           == 0) cfg.rel_clean_window          = atoi(val);
    else if (strcmp(k, "REL_CLEAN_SCALE")            == 0) cfg.rel_clean_scale           = atof(val);
    else if (strcmp(k, "PCHK_PATH")                  == 0) cfg.pchk_path                 = val;
    else if (strcmp(k, "MESSAGE_PATH")               == 0) cfg.message_path              = val;
    else if (strcmp(k, "INDEX_PATH")                 == 0) cfg.index_path                = val;
    else if (strcmp(k, "INDEX_PUNC_PATH")            == 0) cfg.index_punc_path           = val;
    else if (strcmp(k, "INTENSITY_ROOT")             == 0) cfg.intensity_root            = val;
    else if (strcmp(k, "OUTPUT_PREFIX")              == 0) cfg.output_prefix             = val;
    else if (strcmp(k, "SAVESUFFIX")                 == 0) cfg.savesuffix                = val;
    else return false;
    return true;
}

inline pconfig load_params_config(const std::string& cfg_path) {
    pconfig cfg;

    if (cfg_path.empty()) {
        printf("[ParamConfig] No config provided, using defaults.\n");
        return cfg;
    }

    FILE* fp = fopen(cfg_path.c_str(), "r");
    if (!fp) {
        printf("[ParamConfig] Cannot open '%s', using defaults.\n", cfg_path.c_str());
        return cfg;
    }

    char line[1024];
    int line_no = 0;

    while (fgets(line, sizeof(line), fp)) {
        line_no++;

        int len = (int)strlen(line);
        while (len > 0 && (line[len-1] == '\n' || line[len-1] == '\r' || line[len-1] == ' '))
            line[--len] = '\0';

        if (len == 0 || line[0] == '#') continue;

        char key[256] = "", val[768] = "";
        if (sscanf(line, "%255[^=]=%767s", key, val) != 2) {
            printf("[ParamConfig] Line %d: parse error, skipping: '%s'\n", line_no, line);
            continue;
        }

        char* k = key;
        while (*k == ' ') k++;
        int klen = (int)strlen(k);
        while (klen > 0 && k[klen-1] == ' ') k[--klen] = '\0';

        if (!apply_param(cfg, k, val))
            printf("[ParamConfig] Line %d: unknown key '%s', skipping.\n", line_no, k);
    }

    fclose(fp);
    printf("[ParamConfig] Loaded from '%s'\n", cfg_path.c_str());
    return cfg;
}

inline fflags load_feature_flags(const std::string& cfg_path) {
    fflags flags;

    if (cfg_path.empty()) {
        printf("[FeatureFlags] No flag config provided, using defaults.\n");
        return flags;
    }

    FILE* fp = fopen(cfg_path.c_str(), "r");
    if (!fp) {
        printf("[FeatureFlags] Cannot open '%s', using defaults.\n", cfg_path.c_str());
        return flags;
    }

    char line[512];
    int  line_no = 0;

    while (fgets(line, sizeof(line), fp)) {
        line_no++;

        int len = (int)strlen(line);
        while (len > 0 && (line[len-1] == '\n' || line[len-1] == '\r' || line[len-1] == ' '))
            line[--len] = '\0';

        if (len == 0 || line[0] == '#') continue;

        char key[256] = "", val[256] = "";
        if (sscanf(line, "%255[^=]=%255s", key, val) != 2) {
            printf("[FeatureFlags] Line %d: parse error, skipping: '%s'\n", line_no, line);
            continue;
        }

        char* k = key;
        while (*k == ' ') k++;
        int klen = (int)strlen(k);
        while (klen > 0 && k[klen-1] == ' ') k[--klen] = '\0';

        bool bval = false;
        if (strcmp(val, "1") == 0 || strcmp(val, "true") == 0 || strcmp(val, "on") == 0)
            bval = true;
        else if (strcmp(val, "0") == 0 || strcmp(val, "false") == 0 || strcmp(val, "off") == 0)
            bval = false;
        else {
            printf("[FeatureFlags] Line %d: unknown value '%s' for key '%s', skipping.\n",
                   line_no, val, k);
            continue;
        }

        if      (strcmp(k, "USE_MATRIX_CORRECTION")   == 0) flags.use_matrix_correction   = bval;
        else if (strcmp(k, "USE_PHASING_CORRECTION")  == 0) flags.use_phasing_correction  = bval;
        else if (strcmp(k, "USE_INDEL_CORRECTION")    == 0) flags.use_indel_correction    = bval;
        else if (strcmp(k, "USE_EDIT_CLUSTERING")     == 0) flags.use_edit_clustering     = bval;
        else if (strcmp(k, "USE_RELIABILITY_PRUNING") == 0) flags.use_reliability_pruning = bval;
        else if (strcmp(k, "USE_FILTERED_LLR")        == 0) flags.use_filtered_llr        = bval;
        else if (strcmp(k, "USE_REDECODE")            == 0) flags.use_redecode            = bval;
        else if (strcmp(k, "USE_CHASTITY_FILTER")     == 0) flags.use_chastity_filter     = bval;
        else if (strcmp(k, "USE_HIGH_ERROR_RETIRE")   == 0) flags.use_high_error_retire   = bval;
        else if (strcmp(k, "USE_TRACK_RELIABILITY_LLR") == 0) flags.use_track_reliability_llr = bval;
        else {
            printf("[FeatureFlags] Line %d: unknown key '%s', skipping.\n", line_no, k);
        }
    }

    fclose(fp);
    printf("[FeatureFlags] Loaded from '%s'\n", cfg_path.c_str());
    return flags;
}
