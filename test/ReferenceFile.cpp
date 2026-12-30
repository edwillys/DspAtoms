#include "ReferenceFile.h"

#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {
std::vector<std::string> readCells(std::istream& file) {
    std::string line;
    std::getline(file, line);
    std::istringstream row{line};
    std::vector<std::string> cells;
    for (std::string cell; std::getline(row, cell, ',');)
        cells.push_back(cell);
    return cells;
}
} // namespace

tReferenceSignals readReferenceFile(const std::string& name) {
    std::ifstream file{std::string{DSPATOMS_TEST_RESOURCES "/"} + name};
    const auto names = readCells(file);
    tReferenceSignals signals;
    for (auto cells = readCells(file); !cells.empty(); cells = readCells(file))
        for (std::size_t column = 0; column < cells.size(); ++column)
            // Shorter signals end with empty cells.
            if (!cells[column].empty())
                signals[names[column]].push_back(std::stod(cells[column]));
    return signals;
}
