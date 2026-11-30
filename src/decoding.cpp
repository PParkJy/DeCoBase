// LDPC routines adapted from Radford M. Neal's LDPC-codes software (c) 1995-2001,
// originally available from Radford Neal's web page; modified for DeCoBase.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>

#include "main.h"
#include "streaming.h"
#include "decoding.h"

mod2sparse *H;
int max_LLR = 30.0;

void exit_c(void)
{
    exit(1);
}

void *chk_alloc(unsigned n, unsigned size)
{
    void *p = calloc(n, size);
    if (p == 0) {
        fprintf(stderr, "Ran out of memory (while trying to allocate %d bytes)\n", n * size);
        exit_c();
    }
    return p;
}

int intio_read(FILE *f)
{
    unsigned char b[4];
    for (int i = 0; i < 4; i++)
        if (fread(&b[i], 1, 1, f) != 1) return 0;
    int top = b[3] > 127 ? (int)b[3] - 256 : b[3];
    return (top << 24) + (b[2] << 16) + (b[1] << 8) + b[0];
}

FILE *open_file_std(char *fname, const char *mode)
{
    if (strcmp(fname, "-") == 0) {
        switch (mode[0]) {
            case 'r': return stdin;
            case 'w': return stdout;
            default:
                fprintf(stderr, "Bad mode passed to open_file_std: %s\n", mode);
                exit(1);
        }
    }
    return fopen(fname, mode);
}

static mod2entry *alloc_entry(mod2sparse *m)
{
    mod2block *b;
    mod2entry *e;
    if (m->next_free == 0) {
        b = (mod2block*)chk_alloc(1, sizeof *b);
        b->next = m->blocks;
        m->blocks = b;
        for (int k = 0; k < Mod2sparse_block; k++) {
            b->entry[k].left = m->next_free;
            m->next_free = &b->entry[k];
        }
    }
    e = m->next_free;
    m->next_free = e->left;
    e->pr = 0;
    e->lr = 0;
    return e;
}

mod2sparse *mod2sparse_allocate(int n_rows, int n_cols)
{
    if (n_rows <= 0 || n_cols <= 0) {
        fprintf(stderr, "mod2sparse_allocate: Invalid number of rows or columns\n");
        exit_c();
    }
    mod2sparse *m = (mod2sparse*)chk_alloc(1, sizeof *m);
    m->n_rows = n_rows;
    m->n_cols = n_cols;
    m->rows = (mod2entry*)chk_alloc(n_rows, sizeof *m->rows);
    m->cols = (mod2entry*)chk_alloc(n_cols, sizeof *m->cols);
    m->blocks = 0;
    m->next_free = 0;
    for (int i = 0; i < n_rows; i++) {
        mod2entry *e = &m->rows[i];
        e->left = e->right = e->up = e->down = e;
        e->row = e->col = -1;
    }
    for (int j = 0; j < n_cols; j++) {
        mod2entry *e = &m->cols[j];
        e->left = e->right = e->up = e->down = e;
        e->row = e->col = -1;
    }
    return m;
}

void mod2sparse_free(mod2sparse *m)
{
    free(m->rows);
    free(m->cols);
    while (m->blocks != 0) {
        mod2block *b = m->blocks;
        m->blocks = b->next;
        free(b);
    }
}

mod2sparse *mod2sparse_read(FILE *f)
{
    int n_rows = intio_read(f);
    if (feof(f) || ferror(f) || n_rows <= 0) return 0;
    int n_cols = intio_read(f);
    if (feof(f) || ferror(f) || n_cols <= 0) return 0;

    mod2sparse *m = mod2sparse_allocate(n_rows, n_cols);
    int row = -1;
    for (;;) {
        int v = intio_read(f);
        if (feof(f) || ferror(f)) break;
        if (v == 0) {
            return m;
        } else if (v < 0) {
            row = -v - 1;
            if (row >= n_rows) break;
        } else {
            int col = v - 1;
            if (col >= n_cols) break;
            if (row == -1) break;
            mod2sparse_insert(m, row, col);
        }
    }
    mod2sparse_free(m);
    return 0;
}

mod2entry *mod2sparse_insert(mod2sparse *m, int row, int col)
{
    mod2entry *re, *ce, *ne;

    if (row < 0 || row >= mod2sparse_rows(m) || col < 0 || col >= mod2sparse_cols(m)) {
        fprintf(stderr, "mod2sparse_insert: row or column index out of bounds\n");
        exit_c();
    }

    re = mod2sparse_last_in_row(m, row);
    if (!mod2sparse_at_end(re) && mod2sparse_col(re) == col) return re;

    if (mod2sparse_at_end(re) || mod2sparse_col(re) < col) {
        re = re->right;
    } else {
        re = mod2sparse_first_in_row(m, row);
        for (;;) {
            if (!mod2sparse_at_end(re) && mod2sparse_col(re) == col) return re;
            if (mod2sparse_at_end(re) || mod2sparse_col(re) > col) break;
            re = mod2sparse_next_in_row(re);
        }
    }

    ne = alloc_entry(m);
    ne->row = row;
    ne->col = col;
    ne->left = re->left;
    ne->right = re;
    ne->left->right = ne;
    ne->right->left = ne;

    ce = mod2sparse_last_in_col(m, col);
    if (!mod2sparse_at_end(ce) && mod2sparse_row(ce) == row) {
        fprintf(stderr, "mod2sparse_insert: Garbled matrix\n");
        exit_c();
    }
    if (mod2sparse_at_end(ce) || mod2sparse_row(ce) < row) {
        ce = ce->down;
    } else {
        ce = mod2sparse_first_in_col(m, col);
        for (;;) {
            if (!mod2sparse_at_end(ce) && mod2sparse_row(ce) == row) {
                fprintf(stderr, "mod2sparse_insert: Garbled matrix\n");
                exit_c();
            }
            if (mod2sparse_at_end(ce) || mod2sparse_row(ce) > row) break;
            ce = mod2sparse_next_in_col(ce);
        }
    }

    ne->up = ce->up;
    ne->down = ce;
    ne->up->down = ne;
    ne->down->up = ne;
    return ne;
}

void mod2sparse_mulvec(mod2sparse *m, char *u, char *v)
{
    int M = mod2sparse_rows(m);
    int N = mod2sparse_cols(m);
    for (int i = 0; i < M; i++) v[i] = 0;
    for (int j = 0; j < N; j++) {
        if (u[j]) {
            for (mod2entry *e = mod2sparse_first_in_col(m, j); !mod2sparse_at_end(e);
                 e = mod2sparse_next_in_col(e))
                v[mod2sparse_row(e)] ^= 1;
        }
    }
}

void read_pchk(char *pchk_file)
{
    FILE *f = open_file_std(pchk_file, "rb");
    if (f == NULL) {
        fprintf(stderr, "Can't open parity check file: %s\n", pchk_file);
        exit_c();
    }
    if (intio_read(f) != ('P' << 8) + 0x80) {
        fprintf(stderr, "File %s doesn't contain a parity check matrix\n", pchk_file);
        exit_c();
    }
    H = mod2sparse_read(f);
    if (H == 0) {
        fprintf(stderr, "Error reading parity check matrix from %s\n", pchk_file);
        exit_c();
    }
    fclose(f);
}

int check(mod2sparse *H, char *dblk, char *pchk)
{
    int M = mod2sparse_rows(H);
    mod2sparse_mulvec(H, dblk, pchk);
    int c = 0;
    for (int i = 0; i < M; i++) c += pchk[i];
    return c;
}

unsigned prprp_decode(mod2sparse *H, double *lratio, char *dblk, char *pchk,
                      long *bit_err_cnt, long *iter_bit, long *iter_frame, long *iter_check,
                      char *message, int rank, int n_shortening, int max_iter)
{
    int N = mod2sparse_cols(H);
    int n, c, i;
    long err_count;

    double *lr = (double*)calloc(N, sizeof(double));
    for (i = 0; i < N; i++) lr[i] = exp(lratio[i]);
    for (i = 0; i < n_shortening; i++) lr[i] = exp(max_LLR);

    initprp(H, lr, dblk);

    for (n = 0; ; n++) {
        c = check(H, dblk, pchk);

        err_count = 0;
        for (i = n_shortening; i < N - rank; i++)
            if (message[i] != (dblk[i] ? '1' : '0')) err_count++;

        iter_bit[n] += err_count;
        if (err_count) iter_frame[n]++;
        iter_check[n] += c;

        if (n == max_iter || n == -max_iter || (max_iter > 0 && c == 0)) {
            *bit_err_cnt = err_count;
            break;
        }
        iterprp(H, lr, dblk, n_shortening);
    }

    free(lr);
    return n;
}

void initprp(mod2sparse *H, double *lratio, char *dblk)
{
    int N = mod2sparse_cols(H);
    for (int j = 0; j < N; j++) {
        for (mod2entry *e = mod2sparse_first_in_col(H, j); !mod2sparse_at_end(e);
             e = mod2sparse_next_in_col(e)) {
            e->pr = lratio[j];
            e->lr = 1;
        }
        dblk[j] = (lratio[j] <= 1.0);
    }
}

void iterprp(mod2sparse *H, double *lratio, char *dblk, int n_shortening)
{
    double pr, dl, t;
    mod2entry *e;
    int M = mod2sparse_rows(H);
    int N = mod2sparse_cols(H);
    double max = exp((long double)max_LLR);
    double min = exp((long double)-max_LLR);

    for (int i = 0; i < M; i++) {
        dl = 1;
        for (e = mod2sparse_first_in_row(H, i); !mod2sparse_at_end(e); e = mod2sparse_next_in_row(e)) {
            e->lr = dl;
            dl *= 1 - 2 / (1 + e->pr);
        }
        dl = 1;
        for (e = mod2sparse_last_in_row(H, i); !mod2sparse_at_end(e); e = mod2sparse_prev_in_row(e)) {
            t = e->lr * dl;
            e->lr = (1 + t) / (1 - t);
            if (e->lr < min) e->lr = min;
            if (e->lr > max) e->lr = max;
            dl *= 1 - 2 / (1 + e->pr);
        }
    }

    for (int j = 0; j < n_shortening; j++) {
        pr = lratio[j];
        for (e = mod2sparse_first_in_col(H, j); !mod2sparse_at_end(e); e = mod2sparse_next_in_col(e)) {
            e->pr = pr;
            pr *= e->lr;
        }
        dblk[j] = (max <= 1.0);
        pr = 1;
        for (e = mod2sparse_last_in_col(H, j); !mod2sparse_at_end(e); e = mod2sparse_prev_in_col(e))
            e->pr = max;
    }

    for (int j = n_shortening; j < N; j++) {
        pr = lratio[j];
        for (e = mod2sparse_first_in_col(H, j); !mod2sparse_at_end(e); e = mod2sparse_next_in_col(e)) {
            e->pr = pr;
            pr *= e->lr;
        }
        dblk[j] = (pr <= 1.0);
        pr = 1;
        for (e = mod2sparse_last_in_col(H, j); !mod2sparse_at_end(e); e = mod2sparse_prev_in_col(e)) {
            e->pr *= pr;
            if (e->pr < min) e->pr = min;
            if (e->pr > max) e->pr = max;
            pr *= e->lr;
        }
    }
}

int crc_check(int* data, int data_K, int nCRC)
{
    int *gCRC = (int*)calloc(nCRC + 1, sizeof(int));
    int *CRC_temp = (int*)calloc(nCRC + 1, sizeof(int));

    if (nCRC == 15) {
        gCRC[0] = 1, gCRC[1] = 1, gCRC[2] = 1, gCRC[3] = 1, gCRC[4] = 0, gCRC[5] = 1, gCRC[6] = 0, gCRC[7] = 1;
        gCRC[8] = 0, gCRC[9] = 1, gCRC[10] = 1, gCRC[11] = 0, gCRC[12] = 1, gCRC[13] = 1, gCRC[14] = 0, gCRC[15] = 1;
    }
    if (nCRC == 32) {
        gCRC[0] = 1, gCRC[1] = 1, gCRC[2] = 1, gCRC[3] = 0, gCRC[4] = 1, gCRC[5] = 1, gCRC[6] = 0, gCRC[7] = 1;
        gCRC[8] = 1, gCRC[9] = 0, gCRC[10] = 1, gCRC[11] = 1, gCRC[12] = 1, gCRC[13] = 0, gCRC[14] = 0, gCRC[15] = 0;
        gCRC[16] = 1, gCRC[17] = 0, gCRC[18] = 0, gCRC[19] = 0, gCRC[20] = 0, gCRC[21] = 0, gCRC[22] = 1, gCRC[23] = 1;
        gCRC[24] = 0, gCRC[25] = 0, gCRC[26] = 1, gCRC[27] = 0, gCRC[28] = 0, gCRC[29] = 0, gCRC[30] = 0, gCRC[31] = 0;
        gCRC[32] = 1;
    }

    for (int i = 0; i < data_K; i++) {
        CRC_temp[nCRC] = CRC_temp[nCRC - 1] ^ data[i];
        for (int j = 1; j < nCRC; j++) {
            if (gCRC[j] == 1)
                CRC_temp[nCRC - j] = CRC_temp[nCRC - 1 - j] ^ CRC_temp[nCRC];
            else
                CRC_temp[nCRC - j] = CRC_temp[nCRC - 1 - j];
        }
        CRC_temp[0] = CRC_temp[nCRC];
    }

    int fail = 0;
    for (int i = 0; i < nCRC; i++)
        if (data[data_K + i] != CRC_temp[nCRC - i - 1]) { fail = 1; break; }

    free(gCRC);
    free(CRC_temp);
    return fail;
}

int bsearch_i(int arr[], int size, int key)
{
    int left = 0, right = size - 1;
    while (left <= right) {
        int mid = (left + right) / 2;
        if (arr[mid] == key) return mid;
        if (arr[mid] > key) right = mid - 1;
        else left = mid + 1;
    }
    return -1;
}

void seq2bit(unsigned char *sequences, int** bitSequences, int sequenceNum, int sequenceLen)
{
    int bitLen = sequenceLen * 2;
    for (int s = 0; s < sequenceNum; s++) {
        int i = 0;
        for (int j = 0; j < bitLen; j += 2) {
            unsigned char b = sequences[sequenceNum * i + s];
            if (b == 'A')      { bitSequences[s][j] = 0;  bitSequences[s][j + 1] = 0; }
            else if (b == 'C') { bitSequences[s][j] = 0;  bitSequences[s][j + 1] = 1; }
            else if (b == 'G') { bitSequences[s][j] = 1;  bitSequences[s][j + 1] = 0; }
            else if (b == 'T') { bitSequences[s][j] = 1;  bitSequences[s][j + 1] = 1; }
            else               { bitSequences[s][j] = -1; bitSequences[s][j + 1] = -1; }
            i++;
        }
    }
}

long long g_syn_decodes = 0, g_syn_undetected = 0, g_syn_false_reject = 0;
long ldpc_decode(mod2sparse* Hm, double* llr, char* out, char* pchk,
                               long* unsat, long* ber_truth,
                               long* ib, long* ifr, long* ic, char* msg,
                               int rank, int n_short, int max_iter)
{
    long ber = 0;
    const long it = (long)prprp_decode(Hm, llr, out, pchk, &ber, ib, ifr, ic, msg, rank, n_short, max_iter);
    const int M = mod2sparse_rows(Hm);
    long c = 0;
    for (int i = 0; i < M; i++) c += (pchk[i] != 0);
    *unsat = c;
    if (ber_truth) *ber_truth = ber;
    g_syn_decodes++;
    if (c == 0 && ber > 0) g_syn_undetected++;
    if (c > 0 && ber == 0) g_syn_false_reject++;
    return it;
}

int retry_failed_cycles(
    int cycle,
    int index_half,
    int N, int rank, int n_shortening,
    int num_oligo,
    int* all_index,
    int* save_idx,
    std::vector<uint8_t>& decoded_ok,
    std::vector<std::vector<int>>& valid_cl,
    std::vector<uint8_t>& retired,
    std::vector<std::vector<char>>& fix_sequences,
    std::vector<int>& phase_offset,
    char** dec_seq,
    char** temp_message,
    double err_log,
    mod2sparse* H,
    char* chks,
    long* iter,
    long* iter_bit,
    long* iter_frame,
    long* iter_check,
    logbook* logger,
    int MaxIteration,
    std::vector<itrack>& trackers,
    const fflags& flags,
    const pconfig& pcfg,
    std::vector<uint8_t>& frame_ok,
    bool direct_index,
    const std::vector<float>* w_read)
{
    char msg[256];
    int retro_success = 0;
    long dummy_iter[MaxIteration + 1] = {0};

    for (int past_c = index_half; past_c <= cycle; past_c++) {
        if (decoded_ok[past_c]) continue;

        std::vector<double> r_llr1(N, 0.0), r_llr2(N, 0.0);
        for (int ii = 0; ii < n_shortening; ii++) {
            r_llr1[ii] = 30.0; r_llr2[ii] = 30.0;
        }
        for (int ii = n_shortening; ii < N; ii++) {
            if (all_index[ii] == 2) { r_llr1[ii] = 0.0; r_llr2[ii] = 0.0; continue; }
            if (valid_cl[save_idx[ii]].size() == 0) { r_llr1[ii] = 0.0; r_llr2[ii] = 0.0; continue; }

            int ol = save_idx[ii];

            int acs = 0;
            for (int lid : valid_cl[ol]) if (!retired[lid]) acs++;
            bool isc = (acs <= pcfg.small_cluster_size);

            double z1=0, o1=0, z2=0, o2=0;
            double z1f=0, o1f=0, z2f=0, o2f=0;

            for (int lid : valid_cl[ol]) {
                if (retired[lid]) continue;

                if (flags.use_indel_correction) {
                    if (trackers[lid].active) {
                        const rflag f = trackers[lid].aligner->rt_flag;
                        if (f == rflag::TRACK_DEL || f == rflag::TRACK_INS) continue;
                        if (trackers[lid].suspicious &&
                            (f == rflag::TRACK || f == rflag::TEMP)) continue;
                    }
                }

                int oi = direct_index ? past_c : past_c + phase_offset[lid];
                if (oi < 0 || oi >= (int)fix_sequences[lid].size()) continue;
                char obs = fix_sequences[lid][oi];

                const double wr = w_read ? (*w_read)[lid] : 1.0;
                count_base_w(obs, wr, z1, o1, z2, o2);

                if (!(isc && trackers[lid].active))
                    count_base_w(obs, wr, z1f, o1f, z2f, o2f);
            }

            double orig1 = (z1  - o1)  * err_log;
            double orig2 = (z2  - o2)  * err_log;
            double filt1 = (z1f - o1f) * err_log;
            double filt2 = (z2f - o2f) * err_log;

            bool sign_changed1 = (orig1 * filt1 < 0);
            bool sign_changed2 = (orig2 * filt2 < 0);

            r_llr1[ii] = sign_changed1
                       ? filt1
                       : (fabs(filt1) > fabs(orig1) ? filt1 : orig1);
            r_llr2[ii] = sign_changed2
                       ? filt2
                       : (fabs(filt2) > fabs(orig2) ? filt2 : orig2);
        }

        long r1 = 0, r2 = 0;
        long t1 = 0, t2 = 0;
        char* rt1 = (char*)calloc(N, sizeof(char));
        char* rt2 = (char*)calloc(N, sizeof(char));

        dummy_iter[ldpc_decode(H, r_llr1.data(), rt1, chks, &r1, &t1,
                         iter_bit, iter_frame, iter_check,
                         temp_message[(past_c - index_half) * 2],
                         rank, n_shortening, MaxIteration)]++;
        dummy_iter[ldpc_decode(H, r_llr2.data(), rt2, chks, &r2, &t2,
                         iter_bit, iter_frame, iter_check,
                         temp_message[(past_c - index_half) * 2 + 1],
                         rank, n_shortening, MaxIteration)]++;

        {
            const int f1 = (past_c - index_half) * 2, f2 = f1 + 1;
            if (r1 == 0 && t1 == 0 && !frame_ok[f1]) { frame_ok[f1] = 1; retro_success++; }
            if (r2 == 0 && t2 == 0 && !frame_ok[f2]) { frame_ok[f2] = 1; retro_success++; }
        }
        if (r1 == 0 && r2 == 0) {
            decoded_ok[past_c] = 1;
            int dec_cnt = 0;
            for (int jj = n_shortening; jj < N; jj++) {
                if (all_index[jj] == 0) {
                    int b1 = rt1[jj], b2 = rt2[jj];
                    if (!b1 && !b2)      dec_seq[past_c][dec_cnt] = 'A';
                    else if (!b1 && b2)  dec_seq[past_c][dec_cnt] = 'C';
                    else if (b1 && !b2)  dec_seq[past_c][dec_cnt] = 'G';
                    else                 dec_seq[past_c][dec_cnt] = 'T';
                    dec_cnt++;
                }
            }
            sprintf(msg, "Retro-decode: past_cycle=%d succeeded after cycle=%d (BER vs truth %ld/%ld)",
                    past_c+1, cycle+1, t1, t2);
            logger->info(msg);
        } else {
            sprintf(msg, "Retro-decode failed: past_cycle=%d, unsat1=%ld, unsat2=%ld (BER1=%ld, BER2=%ld vs truth)",
                    past_c+1, r1, r2, t1, t2);
            logger->info(msg);
        }
        free(rt1); free(rt2);
    }
    return retro_success;
}
