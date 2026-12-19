#pragma once

#include "crystalmodel.h"

#include <string_view>

namespace crystal {

struct CifImport {
    CrystalModel model;
    std::string blockName;
    std::string symmetrySource;
    std::size_t operationCount;
    bool hasPartialOccupancy;
    std::vector<std::string> inputOperations;
    int declaredNumber;
    std::string hermannMauguin, hall, coordinateSystem;
};

// Symmetry images of one site closer than this (in angstroms) are the same atom with rounded coordinates.
inline constexpr double specialPositionTolerance = 0.02;
CifImport importCif(std::string_view contents, double bondRatio = defaultBondRatio);
std::string exportCif(const CifImport &structure);

struct SpaceGroupCheck {
    std::string symbol;
    int number;
    std::size_t independentSites;
    std::string revisedCif; // Populated only for a revision.
};

inline constexpr double symmetryTolerance = 0.001; // Cartesian distance in angstroms.
SpaceGroupCheck checkSpaceGroup(const CrystalModel &model, const std::vector<std::string> &inputOperations,
                                int declaredNumber);

}
