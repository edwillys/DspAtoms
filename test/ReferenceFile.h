#pragma once

#include <map>
#include <string>
#include <vector>

/** The columns of a file in test/res by name. scripts/generate_references.py writes these files. */
using tReferenceSignals = std::map<std::string, std::vector<double>>;

tReferenceSignals readReferenceFile(const std::string& name);
