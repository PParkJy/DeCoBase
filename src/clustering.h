// Tailored clustering derived from starcode (c) 2014 Guillaume Filion, Eduard Valera Zorita,
// Pol Cusco; GNU GPL v3 or later. Revised by Jiyeon Park for DeCoBase.
#pragma once

#include <vector>

void index_clustering(unsigned char* seqs, int numseq, int lenidx,
                      std::vector<std::vector<int>>& clustered, int thrmax);

void tailored_clustering(int tau, int thrmax, char** dec_seq, char** rec_seq,
                         int num_dec, int num_rec,
                         std::vector<std::vector<int>>& v, std::vector<int>& unvalid_cl,
                         int thres_sub, int thres_del, int thres_ins, int org_len);

inline char acgt_or_filler(char b) {
    return (b == 'A' || b == 'C' || b == 'G' || b == 'T') ? b : 'A';
}

inline char complement_base(char b) {
    switch (b) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default:  return b;
    }
}
