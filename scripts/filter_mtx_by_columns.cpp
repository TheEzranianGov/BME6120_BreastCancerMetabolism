#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: filter_mtx_by_columns MTX_COLUMN_FILE MTX_FILE OUT_PREFIX\n";
        return 2;
    }

    std::unordered_map<int, int> column_map;
    std::ifstream columns(argv[1]);
    std::string token;
    int local_column = 0;
    while (columns >> token) {
        int original_column = std::stoi(token);
        column_map[original_column] = local_column++;
    }

    FILE* input = std::fopen(argv[2], "rb");
    if (!input) {
        std::cerr << "Cannot open MTX file\n";
        return 2;
    }

    char line[1024];
    if (!std::fgets(line, sizeof(line), input)) return 2;
    if (!std::fgets(line, sizeof(line), input)) return 2;

    int rows = 0, cols = 0;
    std::uint64_t nnz = 0;
    std::sscanf(line, "%d %d %llu", &rows, &cols, &nnz);

    std::string prefix(argv[3]);
    FILE* rows_out = std::fopen((prefix + "_rows.bin").c_str(), "wb");
    FILE* cols_out = std::fopen((prefix + "_cols.bin").c_str(), "wb");
    FILE* vals_out = std::fopen((prefix + "_vals.bin").c_str(), "wb");

    std::uint64_t kept = 0;
    while (std::fgets(line, sizeof(line), input)) {
        char* end = line;
        char* next = line;
        while (*next == ' ' || *next == '\t') ++next;
        char* row_text = next;
        while (*next != ' ' && *next != '\t' && *next != '\n' && *next != '\0') ++next;
        if (*next == '\0') continue;
        *next++ = '\0';

        while (*next == ' ' || *next == '\t') ++next;
        char* col_text = next;
        while (*next != ' ' && *next != '\t' && *next != '\n' && *next != '\0') ++next;
        if (*next == '\0') continue;
        *next++ = '\0';

        while (*next == ' ' || *next == '\t') ++next;
        char* val_text = next;
        while (*val_text != '\n' && *val_text != '\0') ++val_text;
        *val_text = '\0';

        int row = std::atoi(row_text) - 1;
        int original_col = std::atoi(col_text) - 1;
        auto found = column_map.find(original_col);
        if (found == column_map.end()) continue;

        int col = found->second;
        float val = std::strtof(next, &end);

        std::fwrite(&row, sizeof(row), 1, rows_out);
        std::fwrite(&col, sizeof(col), 1, cols_out);
        std::fwrite(&val, sizeof(val), 1, vals_out);
        ++kept;
    }

    std::fclose(input);
    std::fclose(rows_out);
    std::fclose(cols_out);
    std::fclose(vals_out);

    std::ofstream meta(prefix + "_meta.txt");
    meta << rows << "\n" << column_map.size() << "\n" << kept << "\n";
    std::cout << kept << "\n";
    return 0;
}
