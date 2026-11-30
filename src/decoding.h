// LDPC routines adapted from Radford M. Neal's LDPC-codes software (c) 1995-2001,
// originally available from Radford Neal's web page; modified for DeCoBase.
#pragma once

#include <cstdio>
#include <cstdint>
#include <vector>

struct itrack;
struct fflags;
struct pconfig;
class logbook;

typedef struct mod2entry {
    int row, col;
    struct mod2entry *left, *right, *up, *down;
    double pr, lr;
} mod2entry;

#define Mod2sparse_block 10

typedef struct mod2block {
    struct mod2block *next;
    mod2entry entry[Mod2sparse_block];
} mod2block;

typedef struct {
    int n_rows;
    int n_cols;
    mod2entry *rows;
    mod2entry *cols;
    mod2block *blocks;
    mod2entry *next_free;
} mod2sparse;

#define mod2sparse_first_in_row(m,i) ((m)->rows[i].right)
#define mod2sparse_first_in_col(m,j) ((m)->cols[j].down)
#define mod2sparse_last_in_row(m,i) ((m)->rows[i].left)
#define mod2sparse_last_in_col(m,j) ((m)->cols[j].up)
#define mod2sparse_next_in_row(e) ((e)->right)
#define mod2sparse_next_in_col(e) ((e)->down)
#define mod2sparse_prev_in_row(e) ((e)->left)
#define mod2sparse_prev_in_col(e) ((e)->up)
#define mod2sparse_at_end(e) ((e)->row<0)
#define mod2sparse_row(e) ((e)->row)
#define mod2sparse_col(e) ((e)->col)
#define mod2sparse_rows(m) ((m)->n_rows)
#define mod2sparse_cols(m) ((m)->n_cols)

extern mod2sparse *H;
extern int max_LLR;

void exit_c(void);
void *chk_alloc(unsigned n, unsigned size);
int intio_read(FILE *f);
FILE *open_file_std(char *fname, const char *mode);

mod2sparse *mod2sparse_allocate(int n_rows, int n_cols);
void mod2sparse_free(mod2sparse *m);
mod2sparse *mod2sparse_read(FILE *f);
mod2entry *mod2sparse_insert(mod2sparse *m, int row, int col);
void mod2sparse_mulvec(mod2sparse *m, char *u, char *v);

void read_pchk(char *pchk_file);
int check(mod2sparse *H, char *dblk, char *pchk);

unsigned prprp_decode(mod2sparse *H, double *lratio, char *dblk, char *pchk,
                      long *bit_err_cnt, long *iter_bit, long *iter_frame, long *iter_check,
                      char *message, int rank, int n_shortening, int max_iter);
void initprp(mod2sparse *H, double *lratio, char *dblk);
void iterprp(mod2sparse *H, double *lratio, char *dblk, int n_shortening);

int crc_check(int* data, int data_K, int nCRC);

int bsearch_i(int arr[], int size, int key);
void seq2bit(unsigned char *sequences, int** bitSequences, int sequenceNum, int sequenceLen);

inline void count_base(char base, int& zero1, int& one1, int& zero2, int& one2) {
    switch (base) {
        case 'A': zero1++; zero2++; break;
        case 'C': zero1++; one2++;  break;
        case 'G': one1++;  zero2++; break;
        case 'T': one1++;  one2++;  break;
        default: break;
    }
}

inline void count_base_w(char base, double w, double& zero1, double& one1, double& zero2, double& one2) {
    switch (base) {
        case 'A': zero1 += w; zero2 += w; break;
        case 'C': zero1 += w; one2  += w; break;
        case 'G': one1  += w; zero2 += w; break;
        case 'T': one1  += w; one2  += w; break;
        default: break;
    }
}

extern long long g_syn_decodes, g_syn_undetected, g_syn_false_reject;

long ldpc_decode(mod2sparse* Hm, double* llr, char* out, char* pchk,
                 long* unsat, long* ber_truth,
                 long* ib, long* ifr, long* ic, char* msg,
                 int rank, int n_short, int max_iter);

int retry_failed_cycles(
    int cycle, int index_half,
    int N, int rank, int n_shortening, int num_oligo,
    int* all_index, int* save_idx,
    std::vector<uint8_t>& decoded_ok,
    std::vector<std::vector<int>>& valid_cl,
    std::vector<uint8_t>& retired,
    std::vector<std::vector<char>>& fix_sequences,
    std::vector<int>& phase_offset,
    char** dec_seq, char** temp_message,
    double err_log, mod2sparse* H, char* chks,
    long* iter, long* iter_bit, long* iter_frame, long* iter_check,
    logbook* logger, int MaxIteration,
    std::vector<itrack>& trackers,
    const fflags& flags, const pconfig& pcfg,
    std::vector<uint8_t>& frame_ok,
    bool direct_index = false,
    const std::vector<float>* w_read = nullptr);
