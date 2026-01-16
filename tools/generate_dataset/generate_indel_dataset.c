#include <stdio.h>
#include <stdlib.h>
#include <getopt.h>
#include <string.h>
#include <time.h>
#include <stdbool.h>

// DNA alphabet
char dna[] = {'A', 'C', 'G', 'T'};

// Parameters - same structure as original
typedef struct {
    int num_reads;
    char *output;
    int length;
    int balanced_indels_num;
    int balanced_indels_max_length;
    int unbalanced_insertions;
    int unbalanced_deletions;
    int unbalanced_indel_length;
    float diagonal_bandwidth;
} params_t;

// Defaults
params_t params = {
    .num_reads = 1000,
    .output = NULL,
    .length = 100,
    .balanced_indels_num = 0,
    .balanced_indels_max_length = 5,
    .unbalanced_insertions = 0,
    .unbalanced_deletions = 0,
    .unbalanced_indel_length = 5,
    .diagonal_bandwidth = 0.1
};

// Random number generator
int random_range(int min, int max) {
    return min + rand() % (max - min);
}

// Generate random DNA sequence
void generate_dna(char *seq, int len) {
    for (int i = 0; i < len; i++) {
        seq[i] = dna[rand() % 4];
    }
    seq[len] = '\0';
}

// Insert bases at position
void insert_bases(char *text, int *text_len, int pos, int size) {
    // Shift right
    for (int i = *text_len + size - 1; i >= pos + size; i--) {
        text[i] = text[i - size];
    }
    
    // Insert random bases
    for (int i = pos; i < pos + size; i++) {
        text[i] = dna[rand() % 4];
    }
    
    *text_len += size;
}

// Delete bases at position
void delete_bases(char *text, int *text_len, int pos, int size) {
    if (pos + size >= *text_len) return;
    
    // Shift left
    for (int i = pos; i < *text_len - size; i++) {
        text[i] = text[i + size];
    }
    
    *text_len -= size;
}

// Get diagonal position with scatter
int get_diagonal_position(int operation_num, int total_ops, int text_len) {
    int bandwidth = (int)(params.diagonal_bandwidth * params.length);
    
    float progress = (float)(operation_num + 1) / (total_ops + 1);
    int base_pos = (int)(progress * text_len);
    int offset = random_range(-bandwidth/2, bandwidth/2);
    int pos = base_pos + offset;
    
    // Keep in bounds
    if (pos < 0) pos = 0;
    if (pos >= text_len) pos = text_len - 1;
    
    return pos;
}

// Apply balanced indels (insertion + deletion pairs)
void apply_balanced_indels(char *text, int *text_len) {
    if (params.balanced_indels_num == 0) return;
    
    for (int i = 0; i < params.balanced_indels_num; i++) {
        int indel_length = random_range(1, params.balanced_indels_max_length + 1);
        int pos = get_diagonal_position(i * 2, params.balanced_indels_num * 2, *text_len);
        
        // Choose order: 0=deletion first, 1=insertion first
        if (rand() % 2 == 0) {
            // Delete first, then insert nearby
            delete_bases(text, text_len, pos, indel_length);
            int insert_pos = pos + random_range(1, 6);
            if (insert_pos >= *text_len) insert_pos = *text_len;
            insert_bases(text, text_len, insert_pos, indel_length);
        } else {
            // Insert first, then delete nearby
            insert_bases(text, text_len, pos, indel_length);
            int delete_pos = pos + indel_length + random_range(1, 6);
            if (delete_pos < *text_len) {
                delete_bases(text, text_len, delete_pos, indel_length);
            }
        }
    }
}

// Apply unbalanced indels
void apply_unbalanced_indels(char *text, int *text_len) {
    int total_ops = params.unbalanced_insertions + params.unbalanced_deletions;
    if (total_ops == 0) return;
    
    // Create and shuffle operation list
    char *ops = malloc(total_ops);
    int idx = 0;
    
    for (int i = 0; i < params.unbalanced_insertions; i++) ops[idx++] = 'I';
    for (int i = 0; i < params.unbalanced_deletions; i++) ops[idx++] = 'D';
    
    // Shuffle
    for (int i = total_ops - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        char temp = ops[i]; ops[i] = ops[j]; ops[j] = temp;
    }
    
    // Apply operations along diagonal
    for (int i = 0; i < total_ops; i++) {
        int pos = get_diagonal_position(i, total_ops, *text_len);
        
        if (ops[i] == 'I') {
            insert_bases(text, text_len, pos, params.unbalanced_indel_length);
        } else {
            delete_bases(text, text_len, pos, params.unbalanced_indel_length);
        }
    }
    
    free(ops);
}

// Print usage
void usage() {
    printf("USE: ./generate_dataset [OPTIONS]...\n");
    printf("      Options:\n");
    printf("        --output|-o         PATH     Output file\n");
    printf("        --num-patterns|-n   INT      Number of sequence pairs\n");
    printf("        --length|-l         INT      Sequence length\n");
    printf("        --balanced-indels   NUM,MAXLEN    Balanced indel pairs\n");
    printf("        --unbalanced-indels INS,DEL,LENGTH Unbalanced indels\n");
    printf("        --diagonal-bandwidth FLOAT   Bandwidth fraction\n");
    printf("        --help|-h                    Show help\n");
    printf("\nExamples:\n");
    printf("  # Balanced indels\n");
    printf("  ./generate_dataset --balanced-indels 15,6 --diagonal-bandwidth 0.06 -n 1000 -l 10000\n");
    printf("  # Unbalanced indels\n");
    printf("  ./generate_dataset --unbalanced-indels 25,5,6 --diagonal-bandwidth 0.3 -n 1000 -l 10000\n");
}

// Parse arguments - same as original
void parse_arguments(int argc, char **argv) {
    struct option long_options[] = {
        {"num-patterns", required_argument, 0, 'n'},
        {"output", required_argument, 0, 'o'},
        {"length", required_argument, 0, 'l'},
        {"balanced-indels", required_argument, 0, 1002},
        {"unbalanced-indels", required_argument, 0, 1004},
        {"diagonal-bandwidth", required_argument, 0, 1003},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    
    if (argc <= 1) {
        usage();
        exit(0);
    }
    
    int c, option_index;
    while ((c = getopt_long(argc, argv, "n:o:l:h", long_options, &option_index)) != -1) {
        switch (c) {
            case 'n':
                params.num_reads = atoi(optarg);
                break;
            case 'o':
                params.output = optarg;
                break;
            case 'l':
                params.length = atoi(optarg);
                break;
            case 1002: { // --balanced-indels
                char *token = strtok(optarg, ",");
                params.balanced_indels_num = atoi(token);
                token = strtok(NULL, ",");
                if (token) {
                    params.balanced_indels_max_length = atoi(token);
                }
                break;
            }
            case 1004: { // --unbalanced-indels
                char *token = strtok(optarg, ",");
                params.unbalanced_insertions = atoi(token);
                token = strtok(NULL, ",");
                if (token) {
                    params.unbalanced_deletions = atoi(token);
                    token = strtok(NULL, ",");
                    if (token) {
                        params.unbalanced_indel_length = atoi(token);
                    }
                }
                break;
            }
            case 1003: // --diagonal-bandwidth
                params.diagonal_bandwidth = atof(optarg);
                break;
            case 'h':
                usage();
                exit(0);
            default:
                usage();
                exit(1);
        }
    }
}

int main(int argc, char **argv) {
    parse_arguments(argc, argv);
    
    // Determine operation mode
    bool use_balanced = (params.balanced_indels_num > 0);
    bool use_unbalanced = (params.unbalanced_insertions > 0 || params.unbalanced_deletions > 0);
    
    // Check for conflicting modes
    if (use_balanced && use_unbalanced) {
        fprintf(stderr, "Error: Cannot use both --balanced-indels and --unbalanced-indels simultaneously\n");
        exit(1);
    }
    
    if (!use_balanced && !use_unbalanced) {
        fprintf(stderr, "Error: Must specify either --balanced-indels or --unbalanced-indels\n");
        exit(1);
    }
    
    // Open output
    FILE *out = params.output ? fopen(params.output, "w") : stdout;
    if (!out) {
        fprintf(stderr, "Error: Cannot open output file\n");
        exit(1);
    }
    
    // Print summary
    if (use_balanced) {
        printf("Mode: Balanced indels - %d pairs, max length %d, bandwidth %.2f\n",
               params.balanced_indels_num, params.balanced_indels_max_length, params.diagonal_bandwidth);
        printf("Expected net change: 0 bases (balanced)\n");
    } else {
        printf("Mode: Unbalanced indels - %d insertions, %d deletions, length %d, bandwidth %.2f\n",
               params.unbalanced_insertions, params.unbalanced_deletions, 
               params.unbalanced_indel_length, params.diagonal_bandwidth);
        printf("Expected net change: %+d bases\n", 
               (params.unbalanced_insertions - params.unbalanced_deletions) * params.unbalanced_indel_length);
    }
    
    srand(time(NULL));
    
    // Allocate sequences
    int max_len;
    if (use_balanced) {
        max_len = params.length + params.balanced_indels_num * params.balanced_indels_max_length + 100;
    } else {
        max_len = params.length + params.unbalanced_insertions * params.unbalanced_indel_length + 100;
    }
    
    char *pattern = malloc(max_len);
    char *text = malloc(max_len);
    
    // Generate sequence pairs
    for (int i = 0; i < params.num_reads; i++) {
        // Generate identical starting sequences
        generate_dna(pattern, params.length);
        strcpy(text, pattern);
        int text_len = params.length;
        
        // Apply indels based on mode
        if (use_balanced) {
            apply_balanced_indels(text, &text_len);
        } else {
            apply_unbalanced_indels(text, &text_len);
        }
        
        // Output same format as original
        fprintf(out, ">%s\n", pattern);
        fprintf(out, "<%s\n", text);
    }
    
    printf("Generated %d sequence pairs successfully\n", params.num_reads);
    
    // Cleanup
    if (params.output) fclose(out);
    free(pattern);
    free(text);
    
    return 0;
}