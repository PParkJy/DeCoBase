// Tailored clustering derived from starcode (c) 2014 Guillaume Filion, Eduard Valera Zorita,
// Pol Cusco; GNU GPL v3 or later. Revised by Jiyeon Park for DeCoBase.
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <pthread.h>
#include <sys/types.h>
#include <vector>

#include "clustering.h"

#define DESTROY_NODES_YES 1
#define DESTROY_NODES_NO 0
#define TAU 30
#define M 1024
#define MAXBRCDLEN 1023
#define GSTACK_INIT_SIZE 16
#define STARCODE_MAX_TAU 30
#define MAX_K_FOR_LOOKUP 14
#define TRIE_FREE 0
#define TRIE_BUSY 1
#define TRIE_DONE 2
#define PAD 5
#define EOS -1

#define alert() \
  fprintf(stderr, "error `%s' in %s() (%s:%d)\n", strerror(errno), __func__, __FILE__, __LINE__)
#define min(a, b) (((a) < (b)) ? (a) : (b))
#define max(a, b) (((a) > (b)) ? (a) : (b))

struct gstack_t {
   size_t nslots;
   size_t nitems;
   void * items[];
};

struct info_t {
   unsigned int height;
   gstack_t ** pebbles;
};

struct node_t {
   void * child[6];
   uint32_t path;
   char cache[2*TAU+1];
};

struct trie_t {
   node_t * root;
   info_t * info;
};

struct error_value {
   int subs;
   int dels;
   int inss;
   int edits;
};

struct useq_t {
  ssize_t count;
  unsigned int nids;
  ssize_t sphere_c;
  ssize_t sphere_d;
  char* seq;
  char* info;
  gstack_t** matches;
  useq_t* canonical;
  int* seqid;
  ssize_t nerr;
};

struct lookup_t {
  int slen;
  int kmers;
  int* klen;
  unsigned char* lut[];
};

struct sortargs_t {
  useq_t** buf0;
  useq_t** buf1;
  ssize_t size;
  int64_t b;
  int thread;
  ssize_t repeats;
};

struct mtjob_t;

struct mttrie_t {
  char flag;
  int currentjob;
  int njobs;
  mtjob_t* jobs;
};

struct mtplan_t {
  char active;
  int ntries;
  int jobsdone;
  mttrie_t* tries;
  pthread_mutex_t* mutex;
  pthread_cond_t* monitor;
};

struct mtjob_t {
  int start;
  int end;
  int tau;
  int thres_sub;
  int thres_del;
  int thres_ins;
  int length;
  int build;
  int queryid;
  int trieid;
  gstack_t* useqS;
  trie_t* trie;
  node_t* node_pos;
  lookup_t* lut;
  pthread_mutex_t* mutex;
  pthread_cond_t* monitor;
  int* jobsdone;
  char* trieflag;
  char* active;
};

struct idstack_t {
  size_t pos;
  size_t max;
  int* elm;
};

struct arg_t {
   gstack_t ** hits;
   gstack_t ** pebbles;
   char tau;
   int reallen;
   int length;
   int * query;
   int seed_depth;
   int height;
   int thres_sub;
   int thres_del;
   int thres_ins;
};

static const int translate[256] = {
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
 PAD,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,1,0,2,0,0,0,3,0,0,0,0,0,0,0,0,
   0,0,0,0,4,0,0,0,0,0,0,0,0,0,0,0,
   0,1,0,2,0,0,0,3,0,0,0,0,0,0,0,0,
   0,0,0,0,4,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
};

static const int altranslate[256] = {
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
 PAD,6,6,6,6,6,6,6,6,6,6,6,6,0,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,1,6,2,6,6,6,3,6,6,6,6,6,6,6,6,
   6,6,6,6,4,6,6,6,6,6,6,6,6,6,6,6,
   6,1,6,2,6,6,6,3,6,6,6,6,6,6,6,6,
   6,6,6,6,4,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
   6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,6,
};

static const int valid_DNA_char[256] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,
    1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0,
    0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0};

static const char capitalize[128] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11,
    12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
    30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47,
    48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65,
    66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83,
    84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 65, 66, 67, 68, 69,
    70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87,
    88, 89, 90, 123, 124, 125, 126, 127};

static const char init_cache[] = {30,29,28,27,26,25,24,23,22,21,20,19,18,17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0,
                                  1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30};

static int ERROR = 0;
static gstack_t * const TOWER_TOP = NULL;

static void krash(void) __attribute__((__noreturn__));
static void krash(void) {
  fprintf(stderr, "starcode has crashed, please contact guillaume.filion@gmail.com "
                  "for support with this issue.\n");
  abort();
}

static gstack_t* new_gstack(void) {
   gstack_t *s = (gstack_t *)malloc(sizeof(gstack_t) + GSTACK_INIT_SIZE * sizeof(void *));
   if (s == NULL) {
      fprintf(stderr, "error: could not create gstack\n");
      ERROR = __LINE__;
      return NULL;
   }
   s->nitems = 0;
   s->nslots = GSTACK_INIT_SIZE;
   return s;
}

static gstack_t** new_tower(int height) {
   gstack_t **t = (gstack_t **)malloc((height+1) * sizeof(gstack_t *));
   if (t == NULL) {
      fprintf(stderr, "error: could not create tower\n");
      ERROR = __LINE__;
      return NULL;
   }
   for (int i = 0 ; i < height ; i++) {
      t[i] = new_gstack();
      if (t[i] == NULL) {
         ERROR = __LINE__;
         fprintf(stderr, "error: could not initialize tower\n");
         while (--i >= 0) { free(t[i]); t[i] = NULL; }
         free(t);
         return NULL;
      }
   }
   t[height] = TOWER_TOP;
   return t;
}

static void destroy_tower(gstack_t **tower) {
   for (int i = 0 ; tower[i] != TOWER_TOP ; i++) free(tower[i]);
   free(tower);
}

static int push(void *item, gstack_t **stack_addr) {
   gstack_t *stack = *stack_addr;
   if (stack->nitems >= stack->nslots) {
      if (stack->nitems > stack->nslots) return 1;
      size_t new_nslots = 2 * stack->nslots;
      gstack_t *ptr = (gstack_t *)realloc(stack, sizeof(gstack_t) + new_nslots * sizeof(void *));
      if (ptr == NULL) {
         stack->nitems++;
         ERROR = __LINE__;
         return 1;
      }
      *stack_addr = stack = ptr;
      stack->nslots = new_nslots;
   }
   stack->items[stack->nitems++] = item;
   return 0;
}

static int check_trie_error_and_reset(void) {
   if (ERROR) {
      int last = ERROR;
      ERROR = 0;
      return last;
   }
   return 0;
}

static int get_height(trie_t *trie) { return trie->info->height; }

static void init_matrix(int length, int ** edit_matrix) {
   for (int j = 0; j < length+1 ; j++)
      for (int k = 0; k < length+1 ; k++) {
         if (j == 0) edit_matrix[j][k] = k;
         else if (k == 0) edit_matrix[j][k] = j;
         else edit_matrix[j][k] = -3;
      }
}

static error_value find_err(int end_depth, int ** edit_matrix) {
   error_value errs;
   int err_subs = 0, err_dels = 0, err_inss = 0;
   int edit_err = edit_matrix[end_depth][end_depth];
   int err_edits = 0;
   int row = end_depth, col = end_depth;
   int del_chk = 0, ins_chk = 0;

   while (err_edits < edit_err) {
      if (edit_matrix[row][col] == 0)
         break;
      if (row == 0 && col > 0) { err_inss++; col--; continue; }
      else if (col == 0 && row > 0) { err_dels++; row--; continue; }

      if ((edit_matrix[row][col] == edit_matrix[row-1][col-1] + 1) && (edit_matrix[row-1][col-1] + 1 >= 0) && (row-1 >= 0) && (col-1 >= 0)) {
         err_subs++; row--; col--;
         del_chk = 0; ins_chk = 0;
      }
      else if ((edit_matrix[row][col] == edit_matrix[row-1][col] + 1) && (edit_matrix[row-1][col] + 1 >= 0) && (row-1 >= 0) && (col >= 0)) {
         err_dels++; row--;
         del_chk = 1;
         if (ins_chk == 1) { err_dels--; err_inss--; err_subs++; ins_chk = 0; }
      }
      else if ((edit_matrix[row][col] == edit_matrix[row][col-1] + 1) && (edit_matrix[row][col-1] + 1 >= 0) && (row >= 0) && (col-1 >= 0)) {
         err_inss++; col--;
         ins_chk = 1;
         if (del_chk == 1) { err_dels--; err_inss--; err_subs++; del_chk = 0; }
      }
      else if ((edit_matrix[row][col] == edit_matrix[row-1][col-1]) && (row-1 >= 0) && (col-1 >= 0)) {
         del_chk = 0; ins_chk = 0;
         row--; col--;
      }
      err_edits = err_subs + err_dels + err_inss;
   }

   errs.subs = err_subs;
   errs.dels = err_dels;
   errs.inss = err_inss;
   errs.edits = err_subs + err_dels + err_inss;
   return errs;
}

static int real_strlen(const char *str) {
    int count = 0;
    while (*str != '\0') {
        if (*str != ' ') count++;
        str++;
    }
    return count;
}

static void dash(node_t * __restrict__ node, const int * __restrict__ suffix,
                 struct arg_t arg, struct error_value errs, const int trie_pad)
{
   int c;
   node_t *child;
   while ((c = *suffix++) != EOS) {
      if ((c > 4) || (child = (node_t *) node->child[c]) == NULL) return;
      node = child;
   }
   if (arg.reallen == arg.height - trie_pad) {
      if (errs.edits <= arg.tau)
         if (push(node, arg.hits + arg.tau)) ERROR = __LINE__;
   }
   else if (arg.reallen < arg.height - trie_pad) {
      if (errs.edits - (arg.height - arg.reallen) <= arg.tau)
         if (push(node, arg.hits + arg.tau)) ERROR = __LINE__;
   }
}

static void poucet(node_t * __restrict__ node, const int depth, struct arg_t arg,
                   int length, int ** edit_matrix, int trie_pad)
{
   char *pcache = node->cache + TAU;
   int maxa = min((depth-1), arg.tau);
   unsigned char mmatch;
   unsigned char shift;
   char common[31] = {1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31};
   int32_t path = node->path;

   if (maxa > 0) {
      mmatch = (arg.query[depth-1] == PAD ? 0 : pcache[maxa]) +
                  ((path >> 4*(maxa-1) & 15) != arg.query[depth]);
      shift = min(pcache[maxa-1], common[maxa]) + 1;
      common[maxa-1] = min(mmatch, shift);
      for (int a = maxa-1 ; a > 0 ; a--) {
         mmatch = pcache[a] + ((path >> 4*(a-1) & 15) != arg.query[depth]);
         shift = min(pcache[a-1], common[a]) + 1;
         common[a-1] = min(mmatch, shift);
      }
   }

   node_t *child;
   for (int i = 0 ; i < 6 ; i++) {
      if ((child = (node_t*)node->child[i]) == NULL) continue;
      if (i == 5) trie_pad++;

      char local_cache[] = {31,30,29,28,27,26,25,24,23,22,21,20,19,18,17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0,
                            1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31};
      char *ccache = depth == arg.height ? local_cache + 31 : child->cache + TAU;
      memcpy(ccache+1, common, TAU * sizeof(char));

      if (maxa > 0) {
         mmatch = ((path & 15) == PAD ? 0 : pcache[-maxa]) + (i != arg.query[depth-maxa]);
         shift = min(pcache[1-maxa], maxa+1) + 1;
         ccache[-maxa] = min(mmatch, shift);
         for (int a = maxa-1 ; a > 0 ; a--) {
            mmatch = pcache[-a] + (i != arg.query[depth-a]);
            shift = min(pcache[1-a], ccache[-a-1]) + 1;
            ccache[-a] = min(mmatch, shift);
         }
      }

      mmatch = pcache[0] + (i != arg.query[depth]);
      shift = min(ccache[-1], ccache[1]) + 1;
      ccache[0] = min(mmatch, shift);

      edit_matrix[depth][depth] = ccache[0];
      for (int a = maxa ; a > 0 ; a--) {
         edit_matrix[depth-a][depth] = common[a-1];
         edit_matrix[depth][depth-a] = ccache[-a];
      }
      edit_matrix[depth-1][depth-1] = pcache[0];
      if (i == 5) edit_matrix[depth][0] = 0;
      if (arg.query[depth] == 5) edit_matrix[0][depth] = 0;
      edit_matrix[0][0] = 0;

      if (ccache[0] > arg.tau) continue;

      if (depth == arg.height) {
         error_value errs = find_err(depth, edit_matrix);
         if (arg.reallen == arg.height - trie_pad) {
            if (errs.edits <= arg.tau)
               if (push(child, arg.hits + ccache[0])) ERROR = __LINE__;
         }
         else {
            int len_diff = arg.reallen - (arg.height - trie_pad);
            if (len_diff < 0) len_diff *= -1;
            if (errs.edits - len_diff <= arg.tau)
               if (push(child, arg.hits + ccache[0])) ERROR = __LINE__;
         }
         continue;
      }

      if (depth <= arg.seed_depth)
         if (push(child, (arg.pebbles)+depth)) ERROR = __LINE__;

      if (depth > arg.seed_depth) {
         int can_dash = 1;
         for (int a = -maxa ; a < maxa+1 ; a++)
            if (ccache[a] < arg.tau) { can_dash = 0; break; }
         if (can_dash) {
            error_value errs = find_err(depth, edit_matrix);
            dash(child, arg.query+depth+1, arg, errs, trie_pad);
            continue;
         }
      }

      poucet(child, depth+1, arg, length, edit_matrix, trie_pad);
   }
}

static int search(trie_t * trie, const char * query, const int tau, gstack_t ** hits,
                  int start_depth, const int seed_depth,
                  const int thres_sub, const int thres_del, const int thres_ins)
{
   ERROR = 0;
   int height = get_height(trie);
   if (tau > TAU) {
      fprintf(stderr, "error: requested tau greater than %d\n", TAU);
      return __LINE__;
   }
   int length = strlen(query);
   int real_length = real_strlen(query);
   if (length > height) {
      fprintf(stderr, "error: query longer than allowed max\n");
      return __LINE__;
   }

   info_t *info = trie->info;
   start_depth = 0;
   for (int i = start_depth+1 ; i <= min(seed_depth, height) ; i++)
      info->pebbles[i]->nitems = 0;

   int translated[M];
   translated[0] = length;
   translated[length+1] = EOS;
   for (int i = max(0, start_depth-TAU) ; i < length ; i++)
      translated[i+1] = altranslate[(int) query[i]];

   struct arg_t arg = {
      .hits = hits,
      .pebbles = info->pebbles,
      .tau = (char)tau,
      .reallen = real_length,
      .length = length,
      .query = translated,
      .seed_depth = seed_depth,
      .height = height,
      .thres_sub = thres_sub,
      .thres_del = thres_del,
      .thres_ins = thres_ins,
   };

   int **edit_matrix = (int **)calloc(length+1, sizeof(int *));
   for (int j = 0; j < length+1; j++)
      edit_matrix[j] = (int *)calloc(length+1, sizeof(int));
   init_matrix(length, edit_matrix);

   gstack_t *pebbles = info->pebbles[start_depth];
   for (unsigned int i = 0 ; i < pebbles->nitems ; i++)
      poucet((node_t *) pebbles->items[i], start_depth + 1, arg, length, edit_matrix, 0);

   for (int j = 0 ; j < length+1; j++) free(edit_matrix[j]);
   free(edit_matrix);

   return check_trie_error_and_reset();
}

static node_t* new_trienode(void) {
   node_t *node = (node_t*)calloc(1, sizeof(node_t));
   if (node == NULL) {
      fprintf(stderr, "error: could not create trie node\n");
      ERROR = __LINE__;
      return NULL;
   }
   memcpy(node->cache, init_cache, 2*TAU+1);
   return node;
}

static trie_t* new_trie(unsigned int height) {
   if (height < 1) {
      fprintf(stderr, "error: the minimum trie height is 1\n");
      ERROR = __LINE__;
      return NULL;
   }
   trie_t *trie = (trie_t*)malloc(sizeof(trie_t));
   if (trie == NULL) {
      fprintf(stderr, "error: could not create trie\n");
      ERROR = __LINE__;
      return NULL;
   }
   node_t *root = new_trienode();
   if (root == NULL) {
      fprintf(stderr, "error: could not create root\n");
      ERROR = __LINE__;
      free(trie);
      return NULL;
   }
   info_t *info = (info_t *)malloc(sizeof(info_t));
   if (info == NULL) {
      fprintf(stderr, "error: could not create trie\n");
      ERROR = __LINE__;
      free(root);
      free(trie);
      return NULL;
   }
   info->height = height;
   info->pebbles = new_tower(M);
   if (info->pebbles == NULL || push(root, info->pebbles)) {
      fprintf(stderr, "error: could not create trie\n");
      ERROR = __LINE__;
      free(info);
      free(root);
      free(trie);
      return NULL;
   }
   trie->root = root;
   trie->info = info;
   return trie;
}

static node_t* insert_wo_malloc(node_t * parent, int position, node_t * at_address) {
   if (parent->child[position] != NULL) return NULL;
   node_t *newnode = at_address;
   memset(newnode->child, 0, 6 * sizeof(void *));
   newnode->path = (parent->path << 4) + position;
   memcpy(newnode->cache, init_cache, 2*TAU+1);
   parent->child[position] = newnode;
   return newnode;
}

static void** insert_string_wo_malloc(trie_t * trie, const char * string, node_t ** from_addr) {
   int i;
   int nchar = strlen(string);
   if (nchar != get_height(trie)) {
      fprintf(stderr, "error: can only insert string of length %d\n", get_height(trie));
      ERROR = __LINE__;
      return NULL;
   }
   node_t *node = trie->root;
   for (i = 0 ; i < nchar-1; i++) {
      node_t *child;
      int c = translate[(int) string[i]];
      if ((child = (node_t *) node->child[c]) == NULL) break;
      node = child;
   }
   for ( ; i < nchar-1 ; i++) {
      int c = translate[(int) string[i]];
      node = insert_wo_malloc(node, c, *from_addr);
      (*from_addr)++;
   }
   return node->child + translate[(int) string[nchar-1]];
}

static useq_t* new_useq(int count, char* seq, char* info) {
  if (seq == NULL) return NULL;
  useq_t* u = (useq_t*)calloc(1, sizeof(useq_t));
  if (u == NULL) { alert(); krash(); }
  size_t slen = strlen(seq);
  u->seq = (char*)malloc(slen + 1);
  for (size_t i = 0; i < slen; i++) u->seq[i] = capitalize[(uint8_t)seq[i]];
  u->seq[slen] = 0;
  u->count = count;
  u->nids = 0;
  u->sphere_c = 0;
  u->sphere_d = 0;
  u->nerr = 0;
  u->seqid = NULL;
  if (info != NULL) {
    u->info = strdup(info);
    if (u->info == NULL) { alert(); krash(); }
  }
  return u;
}

static void destroy_useq(useq_t* useq) {
  if (useq->matches != NULL) destroy_tower(useq->matches);
  if (useq->info != NULL) free(useq->info);
  free(useq->seqid);
  free(useq->seq);
  free(useq);
}

static void transfer_useq_ids(useq_t* ud, useq_t* us) {
  if (us->nids < 1) return;
  ud->seqid = (int*)realloc(ud->seqid, (ud->nids + us->nids) * sizeof(int));
  if (ud->seqid == NULL) { alert(); krash(); }
  memcpy(ud->seqid + ud->nids, us->seqid, us->nids * sizeof(int));
  ud->nids += us->nids;
  us->nids = 0;
}

static int addmatch(useq_t* to, useq_t* from, int dist, int maxtau) {
  if (dist > maxtau) return 1;
  to->nerr = dist;
  if (to->matches == NULL) to->matches = new_tower(maxtau + 1);
  return push(from, to->matches + dist);
}

static int seq2id(char* seq, int slen) {
  int seqid = 0;
  int imin = slen > 16 ? slen - 16 : 0;
  for (int i = imin; i < slen; i++) {
    if (seq[i] == 'A' || seq[i] == 'a' || seq[i] == ' ') {
    } else if (seq[i] == 'C' || seq[i] == 'c') seqid += 1;
    else if (seq[i] == 'G' || seq[i] == 'g') seqid += 2;
    else if (seq[i] == 'T' || seq[i] == 't') seqid += 3;
    else return seq[i] == '\0' ? -2 : -1;
    if (i < slen - 1) seqid <<= 2;
  }
  return seqid;
}

static lookup_t* new_lookup(int slen, int maxlen, int tau) {
  lookup_t* lut = (lookup_t*)malloc(2 * sizeof(int) + sizeof(int*) + (tau + 1) * sizeof(char*));
  if (lut == NULL) { alert(); return NULL; }
  int k = slen / (tau + 1);
  int rem = tau - slen % (tau + 1);
  lut->slen = maxlen;
  lut->kmers = tau + 1;
  lut->klen = (int*)calloc(lut->kmers, sizeof(int));
  if (k > MAX_K_FOR_LOOKUP)
    for (int i = 0; i < tau + 1; i++) lut->klen[i] = MAX_K_FOR_LOOKUP;
  else
    for (int i = 0; i < tau + 1; i++) lut->klen[i] = k - (rem-- > 0);
  for (int i = 0; i < tau + 1; i++) {
    size_t nmemb = 1 << max(0, (2 * lut->klen[i] - 3));
    lut->lut[i] = (unsigned char*)calloc(nmemb, sizeof(unsigned char));
    if (lut->lut[i] == NULL) {
      while (--i >= 0) free(lut->lut[i]);
      free(lut);
      alert();
      return NULL;
    }
  }
  return lut;
}

static int lut_search(lookup_t* lut, useq_t* query) {
  int offset = lut->slen;
  for (int i = lut->kmers - 1; i >= 0; i--) {
    offset -= lut->klen[i];
    for (int j = -(lut->kmers - 1 - i); j <= lut->kmers - 1 - i; j++) {
      int seqid = seq2id(query->seq + offset + j, lut->klen[i]);
      if (seqid == -2) return -1;
      if (seqid == -1) continue;
      if ((lut->lut[i][seqid / 8] >> (seqid % 8)) & 1) return 1;
    }
  }
  return 0;
}

static int lut_insert(lookup_t* lut, useq_t* query) {
  int seqlen = strlen(query->seq);
  int offset = lut->slen;
  for (int i = lut->kmers - 1; i >= 0; i--) {
    offset -= lut->klen[i];
    if (offset + lut->klen[i] > seqlen) continue;
    int seqid = seq2id(query->seq + offset, lut->klen[i]);
    if (seqid >= 0) lut->lut[i][seqid / 8] |= (1 << (seqid % 8));
    else if (seqid == -2) return 1;
  }
  return 0;
}

static void* nukesort(void* args) {
  sortargs_t* sortargs = (sortargs_t*)args;
  if (sortargs->size < 2) return NULL;

  sortargs_t arg1 = *sortargs, arg2 = *sortargs;
  arg1.size /= 2;
  arg2.size = arg1.size + arg2.size % 2;
  arg2.buf0 += arg1.size;
  arg2.buf1 += arg1.size;
  arg1.b = arg2.b = (arg1.b + 1) % 2;

  if (arg1.thread) {
    arg1.thread = arg2.thread = arg1.thread - 1;
    pthread_t thread1, thread2;
    if (pthread_create(&thread1, NULL, nukesort, &arg1) ||
        pthread_create(&thread2, NULL, nukesort, &arg2)) { alert(); krash(); }
    pthread_join(thread1, NULL);
    pthread_join(thread2, NULL);
  } else {
    nukesort(&arg1);
    nukesort(&arg2);
  }

  useq_t** l = (sortargs->b ? arg1.buf0 : arg1.buf1);
  useq_t** r = (sortargs->b ? arg2.buf0 : arg2.buf1);
  useq_t** buf = (sortargs->b ? arg1.buf1 : arg1.buf0);

  ssize_t i = 0, j = 0, idx = 0, repeats = 0;
  int cmp = 0;

  while (i + j < sortargs->size) {
    if (j == arg2.size || r[j] == NULL) {
      memcpy(buf + idx, l + i, (arg1.size - i) * sizeof(useq_t*));
      break;
    }
    if (i == arg1.size || l[i] == NULL) {
      memcpy(buf + idx, r + j, (arg2.size - j) * sizeof(useq_t*));
      break;
    }
    if (l[i] == NULL && r[j] == NULL) break;

    useq_t* ul = (useq_t*)l[i];
    useq_t* ur = (useq_t*)r[j];
    ssize_t sl = strlen(ul->seq);
    ssize_t sr = strlen(ur->seq);
    if (sl == sr) cmp = strcmp(ul->seq, ur->seq);
    else cmp = sl < sr ? -1 : 1;

    if (cmp == 0) {
      ul->count += ur->count;
      transfer_useq_ids(ul, ur);
      destroy_useq(ur);
      buf[idx++] = l[i++];
      j++;
      repeats++;
    } else if (cmp < 0) buf[idx++] = l[i++];
    else buf[idx++] = r[j++];
  }

  sortargs->repeats = repeats + arg1.repeats + arg2.repeats;
  ssize_t offset = sortargs->size - sortargs->repeats;
  memset(buf + offset, 0, sortargs->repeats * sizeof(useq_t*));
  return NULL;
}

static size_t seqsort(useq_t** data, size_t numels, int thrmax) {
  useq_t** buffer = (useq_t**)calloc(numels, sizeof(useq_t*));
  memcpy(buffer, data, numels * sizeof(useq_t*));
  sortargs_t args;
  args.buf0 = data;
  args.buf1 = buffer;
  args.size = numels;
  args.b = 0;
  args.thread = 0;
  args.repeats = 0;
  while ((thrmax >> (args.thread + 1)) > 0) args.thread++;
  nukesort(&args);
  free(buffer);
  return numels - args.repeats;
}

static int pad_useq(gstack_t* useqS, int* median) {
  int maxlen = 0;
  for (size_t i = 0; i < useqS->nitems; i++) {
    int len = strlen(((useq_t*)useqS->items[i])->seq);
    if (len > maxlen) maxlen = len;
  }
  size_t* count = (size_t*)calloc(maxlen + 1, sizeof(size_t));
  char* spaces = (char*)malloc(maxlen + 1);
  if (spaces == NULL || count == NULL) { alert(); krash(); }
  for (int i = 0; i < maxlen; i++) spaces[i] = ' ';
  spaces[maxlen] = '\0';

  for (size_t i = 0; i < useqS->nitems; i++) {
    useq_t* u = (useq_t*)useqS->items[i];
    int len = strlen(u->seq);
    count[len]++;
    if (len == maxlen) continue;
    char* padded = (char*)malloc(maxlen + 1);
    if (padded == NULL) { alert(); krash(); }
    memcpy(padded, spaces, maxlen + 1);
    memcpy(padded + maxlen - len, u->seq, len);
    free(u->seq);
    u->seq = padded;
  }

  *median = 0;
  size_t ccount = 0;
  do {
    ccount += count[++(*median)];
  } while (ccount < useqS->nitems / 2);

  free(count);
  free(spaces);
  return maxlen;
}

static void unpad_useq(gstack_t* useqS) {
  int len = strlen(((useq_t*)useqS->items[0])->seq);
  for (size_t i = 0; i < useqS->nitems; i++) {
    useq_t* u = (useq_t*)useqS->items[i];
    int pad = 0;
    while (u->seq[pad] == ' ') pad++;
    char* unpadded = (char*)calloc((len - pad + 1), sizeof(char));
    if (unpadded == NULL) { alert(); krash(); }
    memcpy(unpadded, u->seq + pad, len - pad + 1);
    free(u->seq);
    u->seq = unpadded;
  }
}

static long count_trie_nodes(useq_t** seqs, int start, int end) {
  int seqlen = strlen(seqs[start]->seq) - 1;
  long count = seqlen;
  for (int i = start + 1; i < end; i++) {
    char* a = seqs[i - 1]->seq;
    char* b = seqs[i]->seq;
    int prefix = 0;
    while (a[prefix] == b[prefix]) prefix++;
    count += seqlen - prefix;
  }
  return count;
}

static void* do_query(void* args) {
  mtjob_t* job = (mtjob_t*)args;
  gstack_t* useqS = job->useqS;
  trie_t* trie = job->trie;
  lookup_t* lut = job->lut;
  const int tau = job->tau;
  node_t* node_pos = job->node_pos;

  gstack_t** hits = new_tower(tau + 1);
  if (hits == NULL) { alert(); krash(); }

  useq_t* last_query = NULL;

  for (int i = job->start; i <= job->end; i++) {
    useq_t* query = (useq_t*)useqS->items[i];
    int do_search = lut_search(lut, query) == 1;

    void** data = NULL;
    if (job->build) {
      if (lut_insert(lut, query)) { alert(); krash(); }
      data = insert_string_wo_malloc(trie, query->seq, &node_pos);
      if (data == NULL || *data != NULL) { alert(); krash(); }
    }

    if (do_search) {
      int trail = 0;
      if (i < job->end) {
        useq_t* next_query = (useq_t*)useqS->items[i + 1];
        while (query->seq[trail] == next_query->seq[trail]) trail++;
      }
      int start = 0;
      if (last_query != NULL)
        while (query->seq[start] == last_query->seq[start]) start++;

      for (int j = 0; hits[j] != TOWER_TOP; j++) hits[j]->nitems = 0;

      int err = search(trie, query->seq, tau, hits, start, trail,
                       job->thres_sub, job->thres_del, job->thres_ins);
      if (err) { alert(); krash(); }

      for (int j = 0; hits[j] != TOWER_TOP; j++)
        if (hits[j]->nitems > hits[j]->nslots) {
          fprintf(stderr, "warning: incomplete search (%s)\n", query->seq);
          break;
        }

      for (int dist = 1; dist < tau + 1; dist++) {
        for (size_t j = 0; j < hits[dist]->nitems; j++) {
          useq_t* match = (useq_t*)hits[dist]->items[j];
          pthread_mutex_lock(job->mutex + job->queryid);
          if (addmatch(query, match, dist, tau)) {
            fprintf(stderr, "Please contact guillaume.filion@gmail.com for support with this issue.\n");
            abort();
          }
          pthread_mutex_unlock(job->mutex + job->queryid);
          pthread_mutex_lock(job->mutex + job->trieid);
          if (addmatch(match, query, dist, tau)) {
            fprintf(stderr, "Please contact guillaume.filion@gmail.com for support with this issue.\n");
            abort();
          }
          pthread_mutex_unlock(job->mutex + job->trieid);
        }
      }
      last_query = query;
    }

    if (job->build) *data = query;
  }

  destroy_tower(hits);

  pthread_mutex_lock(job->mutex);
  *(job->active) -= 1;
  *(job->jobsdone) += 1;
  *(job->trieflag) = TRIE_FREE;
  pthread_cond_signal(job->monitor);
  pthread_mutex_unlock(job->mutex);
  return NULL;
}

static mtplan_t* plan_mt(int tau, int height, int medianlen, int ntries, gstack_t* useqS,
                         int thres_sub, int thres_del, int thres_ins, int org_len)
{
  if (ntries < 1) { alert(); krash(); }

  mtplan_t* mtplan = (mtplan_t*)malloc(sizeof(mtplan_t));
  if (mtplan == NULL) { alert(); krash(); }

  pthread_mutex_t* mutex = (pthread_mutex_t*)calloc(ntries + 1, sizeof(pthread_mutex_t));
  pthread_cond_t* monitor = (pthread_cond_t*)malloc(sizeof(pthread_cond_t));
  if (mutex == NULL || monitor == NULL) { alert(); krash(); }
  for (int i = 0; i < ntries + 1; i++) pthread_mutex_init(mutex + i, NULL);
  pthread_cond_init(monitor, NULL);

  mttrie_t* mttries = (mttrie_t*)calloc(ntries, sizeof(mttrie_t));
  if (mttries == NULL) { alert(); krash(); }

  int Q = useqS->nitems / ntries;
  int R = useqS->nitems % ntries;
  int* bounds = (int*)calloc(ntries + 1, sizeof(int));
  for (int i = 0; i < ntries + 1; i++) bounds[i] = Q * i + min(i, R);

  long* nnodes = (long*)calloc(ntries, sizeof(long));
  for (int i = 0; i < ntries; i++)
    nnodes[i] = count_trie_nodes((useq_t**)useqS->items, bounds[i], bounds[i + 1]);

  for (int i = 0; i < ntries; i++) {
    int njobs = (ntries + 1) / 2;
    trie_t* local_trie = new_trie(height);
    node_t* local_nodes = (node_t*)calloc(nnodes[i], sizeof(node_t));
    mtjob_t* jobs = (mtjob_t*)calloc(njobs, sizeof(mtjob_t));
    if (local_trie == NULL || jobs == NULL) { alert(); krash(); }

    lookup_t* local_lut = new_lookup(medianlen, height, tau);
    if (local_lut == NULL) { alert(); krash(); }

    mttries[i].flag = TRIE_FREE;
    mttries[i].currentjob = 0;
    mttries[i].njobs = njobs;
    mttries[i].jobs = jobs;

    for (int j = 0; j < njobs; j++) {
      int idx = (i + j) % ntries;
      jobs[j].start = bounds[idx];
      jobs[j].end = bounds[idx + 1] - 1;
      jobs[j].tau = tau;
      jobs[j].thres_sub = thres_sub;
      jobs[j].thres_del = thres_del;
      jobs[j].thres_ins = thres_ins;
      jobs[j].length = org_len;
      jobs[j].build = (j == 0);
      jobs[j].useqS = useqS;
      jobs[j].trie = local_trie;
      jobs[j].node_pos = local_nodes;
      jobs[j].lut = local_lut;
      jobs[j].mutex = mutex;
      jobs[j].monitor = monitor;
      jobs[j].jobsdone = &(mtplan->jobsdone);
      jobs[j].trieflag = &(mttries[i].flag);
      jobs[j].active = &(mtplan->active);
      jobs[j].queryid = idx + 1;
      jobs[j].trieid = i + 1;
    }
  }

  free(bounds);
  free(nnodes);

  mtplan->active = 0;
  mtplan->ntries = ntries;
  mtplan->jobsdone = 0;
  mtplan->mutex = mutex;
  mtplan->monitor = monitor;
  mtplan->tries = mttries;
  return mtplan;
}

static void run_plan(mtplan_t* mtplan, const int verbose, const int thrmax) {
  int njobs = mtplan->ntries * (mtplan->ntries + 1) / 2;
  int triedone = 0;
  int idx = -1;

  while (triedone < mtplan->ntries) {
    idx = (idx + 1) % mtplan->ntries;
    mttrie_t* mttrie = mtplan->tries + idx;
    pthread_mutex_lock(mtplan->mutex);

    if (mttrie->flag == TRIE_FREE && mtplan->active < thrmax) {
      if (mttrie->currentjob == mttrie->njobs) {
        mttrie->flag = TRIE_DONE;
        triedone++;
      } else {
        mttrie->flag = TRIE_BUSY;
        mtplan->active++;
        mtjob_t* job = mttrie->jobs + mttrie->currentjob++;
        pthread_t thread;
        if (pthread_create(&thread, NULL, do_query, job)) { alert(); krash(); }
        pthread_detach(thread);
        if (verbose)
          fprintf(stderr, "progress: %.2f%% \r", 100 * (float)(mtplan->jobsdone) / njobs);
      }
    }
    while (mtplan->active == thrmax)
      pthread_cond_wait(mtplan->monitor, mtplan->mutex);
    pthread_mutex_unlock(mtplan->mutex);
  }
}

static gstack_t* read_rawseq_from_array(char** sequences, int num_sequences, gstack_t* uSQ) {
  char copy[MAXBRCDLEN];
  char* seq = NULL;
  int count = 0;

  for (int lineno = 0; lineno < num_sequences; lineno++) {
    char* line = sequences[lineno];
    size_t nread = strlen(line);
    if (nread > MAXBRCDLEN) {
      fprintf(stderr, "max sequence length exceeded (%d)\n", MAXBRCDLEN);
      fprintf(stderr, "offending line:\n%s\n", line);
      abort();
    }
    char* temp_line = (char*)malloc(nread + 1);
    if (temp_line == NULL) { alert(); krash(); }
    strcpy(temp_line, line);
    if (temp_line[nread - 1] == '\n') temp_line[nread - 1] = '\0';

    if (sscanf(temp_line, "%s\t%d", copy, &count) != 2) {
      count = 1;
      seq = temp_line;
    } else {
      seq = copy;
    }

    size_t seqlen = strlen(seq);
    for (size_t i = 0; i < seqlen; i++) {
      if (!valid_DNA_char[(int)seq[i]]) {
        fprintf(stderr, "invalid input\n");
        fprintf(stderr, "offending sequence:\n%s\n", seq);
        free(temp_line);
        abort();
      }
    }

    useq_t* u = new_useq(count, seq, NULL);
    if (u == NULL) { free(temp_line); alert(); krash(); }
    u->nids = 1;
    u->seqid = (int*)malloc(sizeof(int));
    if (u->seqid == NULL) { free(temp_line); alert(); krash(); }
    u->seqid[0] = uSQ->nitems + 1;
    push(u, &uSQ);
    free(temp_line);
  }
  return uSQ;
}

static int sphere_size_order(const void* a, const void* b) {
  useq_t* u1 = *((useq_t**)a);
  useq_t* u2 = *((useq_t**)b);
  if (u1->sphere_c == u2->sphere_c) return strcmp(u1->seq, u2->seq);
  return u1->sphere_c < u2->sphere_c ? 1 : -1;
}

static int int_ascending(const void* a, const void* b) {
  return (*(int*)a < *(int*)b) ? -1 : 1;
}

static idstack_t* idstack_new(size_t n_elm) {
  idstack_t* stack = (idstack_t*)malloc(sizeof(idstack_t));
  if (stack == NULL) { alert(); krash(); }
  stack->elm = (int*)calloc(n_elm, sizeof(int));
  if (stack->elm == NULL) { alert(); krash(); }
  stack->pos = 0;
  stack->max = n_elm;
  return stack;
}

static void idstack_push(int* vals, size_t n_val, idstack_t* stack) {
  size_t newsize = stack->max;
  while (stack->pos + n_val > newsize) newsize *= 2;
  if (newsize > stack->max) {
    stack->elm = (int*)realloc(stack->elm, newsize * sizeof(int));
    if (stack->elm == NULL) { alert(); krash(); }
    stack->max = newsize;
  }
  memcpy(stack->elm + stack->pos, vals, n_val * sizeof(int));
  stack->pos += n_val;
}

static void tail_clustering(gstack_t* useqS, int org_len, int crit) {
  for (size_t i = 0; i < useqS->nitems; i++) {
    useq_t* useq = (useq_t*)useqS->items[i];
    if (useq->seqid[0] <= crit) {
      useq->canonical = useq;
      useq->sphere_c = useq->count;
      useq->sphere_d = 0;
      continue;
    }
    if (useq->canonical != NULL) continue;
    useq->canonical = useq;
    useq->sphere_c = useq->count;
    useq->sphere_d = 0;
    if (useq->matches == NULL) continue;

    int found_centroid = 0;
    gstack_t* matches;
    for (int j = 0; (matches = useq->matches[j]) != TOWER_TOP; j++) {
      for (size_t k = 0; k < matches->nitems; k++) {
        useq_t* match = (useq_t*)matches->items[k];
        if (match->seqid[0] <= crit) {
          found_centroid = 1;
          useq->canonical = match;
          match->sphere_c += useq->count;
          useq->sphere_d = j;
          break;
        }
      }
      if (found_centroid == 1) break;
    }
  }

  for (size_t i = 0; i < useqS->nitems; i++) {
    useq_t* useq = (useq_t*)useqS->items[i];
    if (useq->seqid[0] <= crit) continue;
    if (useq->canonical != NULL) continue;
    useq->canonical = useq;
    useq->sphere_c = useq->count;
    useq->sphere_d = 0;
    if (useq->matches == NULL) continue;

    gstack_t* matches;
    for (int j = 0; (matches = useq->matches[j]) != TOWER_TOP; j++) {
      for (size_t k = 0; k < matches->nitems; k++) {
        useq_t* match = (useq_t*)matches->items[k];
        if (match->canonical != NULL) {
          if (j < match->sphere_d) {
            match->canonical->sphere_c -= match->count;
          } else {
            matches->items[k--] = matches->items[--matches->nitems];
            continue;
          }
        }
        useq->sphere_c += match->count;
        match->canonical = useq;
        match->sphere_d = j;
      }
    }
  }
}

void tailored_clustering(int tau, int thrmax, char** dec_seq, char** rec_seq,
                         int num_dec, int num_rec,
                         std::vector<std::vector<int>>& v, std::vector<int>& unvalid_cl,
                         int thres_sub, int thres_del, int thres_ins, int org_len)
{
  int verbose = 1;
  if (verbose) {
    if (thres_sub == 0 && thres_del == 0 && thres_ins == 0)
      fprintf(stderr, "threshold is set by %d not considering each sub, del, ins\n", tau);
    else
      fprintf(stderr, "threshold of sub: %d, del: %d, ins: %d\n", thres_sub, thres_del, thres_ins);
  }

  gstack_t* uSQ = new_gstack();
  if (uSQ == NULL) { alert(); krash(); }

  uSQ = read_rawseq_from_array(dec_seq, num_dec, uSQ);
  uSQ = read_rawseq_from_array(rec_seq, num_rec, uSQ);

  if (uSQ == NULL || uSQ->nitems < 1) {
    fprintf(stderr, "input file empty\n");
    exit(0);
  }

  if (verbose) fprintf(stderr, "sorting\n");
  uSQ->nitems = seqsort((useq_t**)uSQ->items, uSQ->nitems, thrmax);

  size_t ntries = 3 * thrmax + (thrmax % 2 == 0);
  if (uSQ->nitems < ntries) {
    ntries = 1;
    thrmax = 1;
  }

  int med = -1;
  int height = pad_useq(uSQ, &med);
  if (tau < 0) {
    tau = med > 160 ? 30 : 2 + med / 30;
    if (verbose) fprintf(stderr, "setting dist to %d\n", tau);
  }

  mtplan_t* mtplan = plan_mt(tau, height, med, ntries, uSQ, thres_sub, thres_del, thres_ins, org_len);
  run_plan(mtplan, verbose, thrmax);
  if (verbose) fprintf(stderr, "progress: 100.00%%\n");

  free(mtplan->mutex);
  free(mtplan->monitor);
  for (int i = 0 ; i < mtplan->ntries ; i++) {
    free(mtplan->tries[i].jobs->node_pos);
    free(mtplan->tries[i].jobs->lut);
    free(mtplan->tries[i].jobs->trie);
    free(mtplan->tries[i].jobs);
  }
  free(mtplan->tries);
  free(mtplan);

  fprintf(stderr, "\n");
  unpad_useq(uSQ);

  if (verbose) fprintf(stderr, "Tailored clustering\n");

  tail_clustering(uSQ, org_len, num_dec);
  qsort(uSQ->items, uSQ->nitems, sizeof(useq_t*), sphere_size_order);

  for (size_t i = 0; i < uSQ->nitems; i++) {
    std::vector<int> cl;
    useq_t* u = (useq_t*)uSQ->items[i];
    if (u->canonical != u) continue;

    std::vector<int> temp_ids;
    for (unsigned int j = 0; j < u->nids; j++) temp_ids.push_back(u->seqid[j]);

    if (u->matches != NULL) {
      gstack_t* hits;
      for (int j = 0; (hits = u->matches[j]) != TOWER_TOP; j++) {
        int match_id = 0;
        for (size_t k = 0; k < hits->nitems; k++) {
          useq_t* match = (useq_t*)hits->items[k];
          if (match_id != *match->seqid) {
            match_id = *match->seqid;
            if (match->canonical != u) continue;
            for (unsigned int m = 0; m < match->nids; m++) temp_ids.push_back(match->seqid[m]);
          }
        }
      }
    }

    if (!temp_ids.empty()) {
      if (temp_ids[0] <= num_dec) {
        for (int id : temp_ids) cl.push_back(id - 1);
        v.push_back(cl);
      } else {
        for (int id : temp_ids) unvalid_cl.push_back(id - 1);
      }
    }
  }

  free(uSQ);
}

void index_clustering(unsigned char* seqs, int numseq, int lenidx,
                      std::vector<std::vector<int>>& clustered, int thrmax)
{
  gstack_t* uSQ = new_gstack();
  if (uSQ == NULL) { alert(); krash(); }

  char* line = (char*)malloc(lenidx + 1);
  int count = 0;

  for (int num = 0; num < numseq; num++) {
    for (int j = 0; j < lenidx; j++) line[j] = seqs[numseq * j + num];
    line[lenidx] = '\0';
    char* seq = line;
    size_t seqlen = strlen(seq);
    for (size_t i = 0; i < seqlen; i++) {
      if (!valid_DNA_char[(int)seq[i]]) {
        fprintf(stderr, "invalid input\n");
        fprintf(stderr, "offending sequence:\n%s\n", seq);
        abort();
      }
    }
    useq_t* u = new_useq(count, seq, NULL);
    if (u == NULL) { alert(); krash(); }
    u->nids = 1;
    u->seqid = (int*)malloc(sizeof(int));
    if (u->seqid == NULL) { alert(); krash(); }
    u->seqid[0] = uSQ->nitems + 1;
    push(u, &uSQ);
  }
  free(line);

  uSQ->nitems = seqsort((useq_t**)uSQ->items, uSQ->nitems, thrmax);

  idstack_t* idstack = idstack_new(64);
  for (size_t i = 0; i < uSQ->nitems; i++) {
    useq_t* u = (useq_t*)uSQ->items[i];
    idstack->pos = 0;
    idstack_push(u->seqid, u->nids, idstack);
    qsort(idstack->elm, idstack->pos, sizeof(int), int_ascending);
    clustered[idstack->elm[0]-1].push_back(idstack->elm[0]-1);
    for (size_t k = 1; k < idstack->pos; k++)
      clustered[idstack->elm[0]-1].push_back(idstack->elm[k] - 1);
  }

  free(idstack);
  free(uSQ);
}
