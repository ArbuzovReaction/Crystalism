#include "crystalmodel.h"

#include <gemmi/elem.hpp>
#include <gemmi/symmetry.hpp>
#include <gemmi/unitcell.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace crystal {
namespace {

// 展开周期图时，顶点由“位点编号 + 所在晶胞”共同确定。哈希和 operator== 都要用到这两部分。
struct ImageHash {
    std::size_t operator()(const AtomImage &image) const
    {
        std::size_t hash = std::hash<std::size_t>{}(image.site);
        for (int component : image.cell) {
            hash ^= std::hash<int>{}(component) + 0x9e3779b9U + (hash << 6) + (hash >> 2);
        }
        return hash;
    }
};

AtomImage translated(AtomImage neighbor, const CellOffset &offset)
{
    // 邻接表存的是相对平移。当前原子在晶胞 t，沿标记为 Δ 的边走一步就到达晶胞 t + Δ。
    for (std::size_t axis = 0; axis < neighbor.cell.size(); ++axis) {
        neighbor.cell[axis] += offset[axis];
    }
    return neighbor;
}

std::vector<SymmetryOperation> builtinSymmetry(bool diamond)
{
    std::vector<SymmetryOperation> result;
    for (const auto &operation : gemmi::symops_from_hall(diamond ? "F 4d 2 3 -1d" : "-F 4 2 3").all_ops_sorted()) {
        SymmetryOperation converted{};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            converted.translation[axis] = static_cast<double>(operation.tran[axis]) / gemmi::Op::DEN;
            for (std::size_t component = 0; component < 3; ++component) {
                converted.rotation[axis][component] = operation.rot[axis][component] / gemmi::Op::DEN;
            }
        }
        result.push_back(converted);
    }
    return result;
}

using Edge = std::tuple<std::size_t, std::size_t, CellOffset>;

Edge canonicalEdge(std::size_t source, std::size_t target, CellOffset offset)
{
    const Edge forward{source, target, offset};
    for (int &component : offset) {
        component = -component;
    }
    return std::min(forward, Edge{target, source, offset});
}

class OrbitSets {
public:
    explicit OrbitSets(std::size_t size) : parents_(size)
    {
        std::iota(parents_.begin(), parents_.end(), 0);
    }

    std::size_t root(std::size_t index)
    {
        while (index != parents_[index]) {
            parents_[index] = parents_[parents_[index]];
            index = parents_[index];
        }
        return index;
    }

    void join(std::size_t first, std::size_t second)
    {
        first = root(first);
        second = root(second);
        parents_[std::max(first, second)] = std::min(first, second);
    }

private:
    std::vector<std::size_t> parents_;
};

using Translation = std::array<std::int64_t, 3>;

Translation crossProduct(const Translation &first, const Translation &second)
{
    return {first[1] * second[2] - first[2] * second[1],
            first[2] * second[0] - first[0] * second[2],
            first[0] * second[1] - first[1] * second[0]};
}

// 只记录闭合路径产生了几个独立的平移方向。三维空间里保存一条方向和一个法向量就够了。
// 例如 (1,0,0)、(-1,0,0)、(2,0,0) 都沿同一直线，合起来只贡献一个维度。
// 每次 add 只做固定次数的整数运算，时间和额外空间均为 O(1)。
class TranslationRank {
public:
    void add(const Translation &offset)
    {
        if (rank == 0 && offset != Translation{}) {
            // 第一条非零净平移可以反复叠加，说明分量至少沿一个方向无限延伸。
            direction_ = offset;
            rank = 1;
        } else if (rank == 1) {
            // 叉积非零意味着新向量与已知方向不共线。两者张成平面，叉积给出法向量。
            normal_ = crossProduct(direction_, offset);
            if (normal_ != Translation{}) {
                rank = 2;
            }
        } else if (rank == 2 && normal_[0] * offset[0] + normal_[1] * offset[1]
                  + normal_[2] * offset[2] != 0) {
            // 新向量与法向量的点积非零，说明它伸出了这个平面。秩达到三维上限。
            rank = 3;
        }
    }

    int rank = 0;

private:
    Translation direction_{};
    Translation normal_{};
};

}

bool AtomImage::operator==(const AtomImage &other) const
{
    return site == other.site && cell == other.cell;
}

bool AtomImage::operator<(const AtomImage &other) const
{
    return std::tie(site, cell) < std::tie(other.site, other.cell);
}

double covalentRadius(int atomicNumber)
{
    return gemmi::Element(atomicNumber).covalent_r();
}

// 在有限商图上做 BFS：把各晶胞中的同一位点合并为一个顶点，边上仍保留跨胞平移。
// 设商图有 V 个位点、E 条无向边。每个位点入队一次，每条边扫描两次，时间 O(V+E)，辅助空间 O(V)。
std::vector<PeriodicComponent> periodicComponents(const std::vector<std::vector<AtomImage>> &adjacency)
{
    std::vector<PeriodicComponent> components;
    // offsets[v] 同时充当访问标记和路径记录。空值表示未访问，(0,0,0) 是已访问的有效偏移。
    // 记录的偏移是从本分量的根沿 BFS 树走到 v，途中所有边的平移向量之和。
    std::vector<std::optional<Translation>> offsets(adjacency.size());
    for (std::size_t root = 0; root < adjacency.size(); ++root) {
        if (offsets[root]) {
            continue;
        }

        // 每个未访问的根开启一个新分量。各分量独立选取原点，也各自维护平移秩。
        PeriodicComponent component;
        TranslationRank translations;
        std::queue<std::size_t> frontier;
        offsets[root] = Translation{};
        frontier.push(root);
        while (!frontier.empty()) {
            const auto site = frontier.front();
            frontier.pop();
            ++component.siteCount;
            component.sites.push_back(site);
            for (const auto &neighbor : adjacency[site]) {
                // 设当前边为 u → v。经 u 到达 v 的路径偏移为 offsets[u] + Δ(u,v)。
                Translation offset = *offsets[site];
                for (std::size_t axis = 0; axis < offset.size(); ++axis) {
                    offset[axis] += neighbor.cell[axis];
                }
                if (!offsets[neighbor.site]) {
                    // 首次到达 v 时确定树路径。入队前就标记，避免同一层的其他顶点重复入队。
                    offsets[neighbor.site] = offset;
                    frontier.push(neighbor.site);
                } else {
                    // 将新路径接上原树路径的逆向，得到商图中的闭合走法，净平移为
                    // T = offsets[u] + Δ(u,v) - offsets[v]。每条非树边给出一个基本回路。
                    // T = 0 时回到同一原子像。T ≠ 0 时到达根在另一晶胞的像，可以继续平移。
                    // 例如 A 跨到右胞的 B，再原路返回，+1 和 -1 抵消，单凭跨胞边无法断定是链。
                    for (std::size_t axis = 0; axis < offset.size(); ++axis) {
                        offset[axis] -= (*offsets[neighbor.site])[axis];
                    }
                    // 反向扫描会得到 -T，和 T 线性相关，因而无需专门给无向边去重。
                    translations.add(offset);
                }
            }
        }
        // 基本回路的净平移张成全部可达的周期方向。秩 0、1、2、3 分别对应离散基团、链、层、骨架。
        component.dimension = translations.rank;
        components.push_back(std::move(component));
    }
    return components;
}

UnitCell::UnitCell(Coordinates lengths, Coordinates angles)
    : lengths_(lengths), angles_(angles)
{
    for (std::size_t axis = 0; axis < lengths.size(); ++axis) {
        if (!std::isfinite(lengths[axis]) || lengths[axis] <= 0
            || !std::isfinite(angles[axis]) || angles[axis] <= 0 || angles[axis] >= 180) {
            throw std::runtime_error("Invalid cell lengths or angles");
        }
    }
    const gemmi::UnitCell cell(lengths[0], lengths[1], lengths[2], angles[0], angles[1], angles[2]);
    if (!std::isfinite(cell.volume) || cell.volume <= 0
        || !std::isfinite(cell.ar) || !std::isfinite(cell.br) || !std::isfinite(cell.cr)) {
        throw std::runtime_error("Degenerate unit cell");
    }
    reciprocalLengths_ = {cell.ar, cell.br, cell.cr};
    for (std::size_t axis = 0; axis < basis_.size(); ++axis) {
        gemmi::Fractional unit{axis == 0 ? 1.0 : 0.0, axis == 1 ? 1.0 : 0.0, axis == 2 ? 1.0 : 0.0};
        const auto point = cell.orthogonalize_difference(unit);
        basis_[axis] = {point.x, point.y, point.z};
    }
}

const Coordinates &UnitCell::lengths() const { return lengths_; }
const Coordinates &UnitCell::angles() const { return angles_; }
const Coordinates &UnitCell::reciprocalLengths() const { return reciprocalLengths_; }

Coordinates UnitCell::cartesian(const Coordinates &fractional) const
{
    Coordinates point{};
    for (std::size_t axis = 0; axis < point.size(); ++axis) {
        for (std::size_t direction = 0; direction < fractional.size(); ++direction) {
            point[axis] += fractional[direction] * basis_[direction][axis];
        }
    }
    return point;
}

CrystalModel::CrystalModel(Structure structure)
    : cell_(structure == Structure::Diamond ? Coordinates{3.567, 3.567, 3.567}
                                            : Coordinates{5.640, 5.640, 5.640},
            {90, 90, 90})
{
    constexpr std::array<Coordinates, 4> fcc{{{0, 0, 0}, {0, .5, .5}, {.5, 0, .5}, {.5, .5, 0}}};
    const bool diamond = structure == Structure::Diamond;
    for (const auto &position : fcc) {
        sites_.push_back({diamond ? 6 : 17, position, diamond ? "C" : "Cl", {}});
    }
    for (auto position : fcc) {
        if (diamond) {
            for (double &component : position) {
                component += .25;
            }
        } else {
            position[0] = std::fmod(position[0] + .5, 1.0);
        }
        sites_.push_back({diamond ? 6 : 11, position, diamond ? "C" : "Na", {}});
    }
    buildAdjacency(cell_.lengths()[0] * (diamond ? std::sqrt(3.0) / 4 : .5) + 1e-8);
    classifyTypes(builtinSymmetry(diamond));
}

CrystalModel::CrystalModel(UnitCell cell, std::vector<AtomSite> sites,
                           const std::vector<SymmetryOperation> &symmetry, double bondRatio)
    : cell_(std::move(cell)), sites_(std::move(sites)), candidateRatio_(bondRatio)
{
    buildAdjacency(0);
    classifyTypes(symmetry);
}

CrystalModel CrystalModel::withBondRatio(double ratio) const
{
    // Reuse the site mappings, including any cell shifts from coordinate editing.
    auto result = *this;
    result.candidateRatio_ = ratio;
    result.adjacency_.clear();
    result.bondsByType_.clear();
    result.bondTypes_.clear();
    result.bondTypeEnabled_.clear();
    result.buildAdjacency(0);
    result.classifyBonds();
    return result;
}

double CrystalModel::bondRatio(std::size_t type) const
{
    const auto &bond = bondTypes_.at(type);
    return bond.distance / (covalentRadius(sites_[bond.source].atomicNumber)
                          + covalentRadius(sites_[bond.target.site].atomicNumber));
}

void CrystalModel::buildAdjacency(double fixedCutoff)
{
    if (!std::isfinite(candidateRatio_) || candidateRatio_ <= 0)
        throw std::invalid_argument("Invalid bond distance ratio");
    std::vector<double> radii;
    for (const auto &site : sites_) {
        radii.push_back(covalentRadius(site.atomicNumber));
    }

    adjacency_.resize(sites_.size());
    std::int64_t candidates = 0;
    for (std::size_t source = 0; source < sites_.size(); ++source) {
        for (std::size_t target = source; target < sites_.size(); ++target) {
            const double cutoff = fixedCutoff > 0 ? fixedCutoff : candidateRatio_ * (radii[source] + radii[target]);
            Coordinates delta{};
            CellOffset lower{}, upper{};
            std::int64_t boxSize = 1;
            for (std::size_t axis = 0; axis < delta.size(); ++axis) {
                delta[axis] = sites_[target].fractional[axis] - sites_[source].fractional[axis];
                const double bound = cutoff * cell_.reciprocalLengths()[axis] + 1e-9;
                if (bound > 32) {
                    throw std::runtime_error("Unit cell is too small or skewed for neighbor search");
                }
                lower[axis] = static_cast<int>(std::ceil(-bound - delta[axis]));
                upper[axis] = static_cast<int>(std::floor(bound - delta[axis]));
                boxSize *= std::max(0, upper[axis] - lower[axis] + 1);
            }
            candidates += boxSize;
            if (candidates > 10000000) {
                throw std::runtime_error("Neighbor search exceeds the import work limit");
            }
            for (int cellX = lower[0]; cellX <= upper[0]; ++cellX) {
                for (int cellY = lower[1]; cellY <= upper[1]; ++cellY) {
                    for (int cellZ = lower[2]; cellZ <= upper[2]; ++cellZ) {
                        const CellOffset offset{cellX, cellY, cellZ};
                        if (source == target && offset <= CellOffset{}) {
                            continue;
                        }
                        const auto point = cell_.cartesian({delta[0] + cellX, delta[1] + cellY, delta[2] + cellZ});
                        const double squared = point[0] * point[0] + point[1] * point[1] + point[2] * point[2];
                        if (squared >= .2 * .2 && squared <= cutoff * cutoff) {
                            adjacency_[source].push_back({target, offset});
                            adjacency_[target].push_back({source, {-cellX, -cellY, -cellZ}});
                        }
                    }
                }
            }
        }
    }
    for (auto &edges : adjacency_) {
        std::sort(edges.begin(), edges.end(), [](const AtomImage &first, const AtomImage &second) {
            return first.site == second.site ? first.cell < second.cell : first.site < second.site;
        });
        if (edges.size() > 64) {
            throw std::runtime_error("Too many inferred neighbors at one site");
        }
    }
}

const UnitCell &CrystalModel::cell() const
{
    return cell_;
}

const std::vector<AtomSite> &CrystalModel::sites() const
{
    return sites_;
}

const std::vector<AtomImage> &CrystalModel::neighbors(std::size_t site) const
{
    return adjacency_.at(site);
}

AtomImage CrystalModel::SiteMapping::apply(AtomImage atom) const
{
    auto result = images[atom.site];
    for (std::size_t axis = 0; axis < 3; ++axis) {
        for (std::size_t component = 0; component < 3; ++component) {
            result.cell[axis] += rotation[axis][component] * atom.cell[component];
        }
    }
    return result;
}

void CrystalModel::classifyTypes(const std::vector<SymmetryOperation> &symmetry)
{
    using SiteKey = std::tuple<int, int, int, int>;
    constexpr int resolution = 1000000;
    const auto wrapBin = [](int index) { return (index + resolution) % resolution; };
    std::map<SiteKey, std::vector<std::size_t>> siteBins;
    for (std::size_t index = 0; index < sites_.size(); ++index) {
        const auto &site = sites_[index];
        siteBins[{site.atomicNumber, wrapBin(std::lround(site.fractional[0] * resolution)),
                  wrapBin(std::lround(site.fractional[1] * resolution)),
                  wrapBin(std::lround(site.fractional[2] * resolution))}].push_back(index);
    }

    OrbitSets atomOrbits(sites_.size());
    for (const auto &operation : symmetry) {
        SiteMapping mapping{operation.rotation, std::vector<AtomImage>(sites_.size(), {sites_.size(), {}})};
        auto &images = mapping.images;
        for (std::size_t index = 0; index < sites_.size(); ++index) {
            const auto &site = sites_[index];
            Coordinates position = operation.translation;
            CellOffset bin{};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                for (std::size_t component = 0; component < 3; ++component) {
                    position[axis] += operation.rotation[axis][component] * site.fractional[component];
                }
                bin[axis] = std::lround((position[axis] - std::floor(position[axis])) * resolution);
            }
            for (int offsetX = -1; offsetX <= 1 && images[index].site == sites_.size(); ++offsetX) {
                for (int offsetY = -1; offsetY <= 1 && images[index].site == sites_.size(); ++offsetY) {
                    for (int offsetZ = -1; offsetZ <= 1 && images[index].site == sites_.size(); ++offsetZ) {
                        const auto found = siteBins.find({site.atomicNumber, wrapBin(bin[0] + offsetX),
                                                         wrapBin(bin[1] + offsetY), wrapBin(bin[2] + offsetZ)});
                        if (found == siteBins.end()) {
                            continue;
                        }
                        for (const auto candidate : found->second) {
                            AtomImage image{candidate, {}};
                            bool matches = std::abs(sites_[candidate].occupancy - site.occupancy) <= 1e-6;
                            for (std::size_t axis = 0; axis < 3 && matches; ++axis) {
                                const double delta = position[axis] - sites_[candidate].fractional[axis];
                                image.cell[axis] = std::lround(delta);
                                matches = std::abs(delta - image.cell[axis]) <= 1e-6;
                            }
                            if (matches) {
                                images[index] = image;
                                atomOrbits.join(index, candidate);
                                break;
                            }
                        }
                    }
                }
            }
        }
        symmetryMappings_.push_back(std::move(mapping));
    }
    atomTypeBySite_.resize(sites_.size());
    for (std::size_t index = 0; index < sites_.size(); ++index) {
        const auto root = atomOrbits.root(index);
        if (root == index) {
            atomTypeBySite_[index] = atomTypeRepresentatives_.size();
            atomTypeRepresentatives_.push_back(index);
        } else {
            atomTypeBySite_[index] = atomTypeBySite_[root];
        }
    }
    classifyBonds();
}

void CrystalModel::classifyBonds()
{
    std::map<Edge, std::size_t> edgeIndices;
    std::vector<Edge> edges;
    for (std::size_t source = 0; source < sites_.size(); ++source) {
        for (const auto &target : adjacency_[source]) {
            const Edge edge = canonicalEdge(source, target.site, target.cell);
            if (edgeIndices.emplace(edge, edges.size()).second) {
                edges.push_back(edge);
            }
        }
    }
    OrbitSets bondOrbits(edges.size());
    for (const auto &mapping : symmetryMappings_) {
        const auto &images = mapping.images;
        for (std::size_t index = 0; index < edges.size(); ++index) {
            const auto &[source, target, offset] = edges[index];
            if (images[source].site == sites_.size() || images[target].site == sites_.size()) {
                continue;
            }
            auto transformed = mapping.apply({target, offset});
            for (std::size_t axis = 0; axis < 3; ++axis) {
                transformed.cell[axis] -= images[source].cell[axis];
            }
            const auto found = edgeIndices.find(canonicalEdge(images[source].site, transformed.site, transformed.cell));
            if (found != edgeIndices.end()) {
                bondOrbits.join(index, found->second);
            }
        }
    }
    std::vector<std::size_t> typeByEdge(edges.size());
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto &[source, target, offset] = edges[index];
        const auto root = bondOrbits.root(index);
        if (root == index) {
            Coordinates delta{};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                delta[axis] = sites_[target].fractional[axis] - sites_[source].fractional[axis] + offset[axis];
            }
            const auto point = cell_.cartesian(delta);
            typeByEdge[index] = bondTypes_.size();
            bondTypes_.push_back({source, {target, offset}, std::hypot(point[0], point[1], point[2]), 0});
            bondsByType_.emplace_back();
        } else {
            typeByEdge[index] = typeByEdge[root];
        }
        const auto type = typeByEdge[index];
        ++bondTypes_[type].multiplicity;
        bondsByType_[type].emplace_back(source, AtomImage{target, offset});
    }
    initializeBondSelection();
}

void CrystalModel::initializeBondSelection()
{
    enum class Role { Other, SaltMetal, OxoCenter };
    std::vector<Role> roles(sites_.size(), Role::Other);
    // Count ligands on the original short edges only, before any user filtering.
    struct Ligands { int oxygen = 0, halogens = 0; };
    std::vector<Ligands> counts(sites_.size());
    const auto countLigand = [&](std::size_t center, std::size_t neighbor) {
        switch (gemmi::Element(sites_[neighbor].atomicNumber).elem) {
        case gemmi::El::O: ++counts[center].oxygen; break;
        case gemmi::El::F: case gemmi::El::Cl: case gemmi::El::Br: case gemmi::El::I: ++counts[center].halogens; break;
        default: break;
        }
    };
    for (std::size_t type = 0; type < bondTypes_.size(); ++type) {
        auto &bond = bondTypes_[type];
        bond.extendedRange = bondRatio(type) > automaticBondRatio;
        if (bond.extendedRange) continue;
        for (const auto &[source, target] : bondsByType_[type]) {
            countLigand(source, target.site);
            countLigand(target.site, source);
        }
    }
    for (std::size_t i = 0; i < sites_.size(); ++i) {
        const auto &site = sites_[i];
        if (!site.typeSymbol.empty() && site.typeSymbol.back() == '-') continue;
        const auto [oxygen, halogens] = counts[i];
        const auto element = gemmi::Element(site.atomicNumber).elem;
        const auto group = gemmi::element_group(element);
        if (element != gemmi::El::H && (group == 1 || group == 2) && oxygen + halogens > 0) {
            roles[i] = Role::SaltMetal;
        } else if (oxygen >= 3 && (element == gemmi::El::B || element == gemmi::El::Al
                                || element == gemmi::El::Si || element == gemmi::El::P)) {
            roles[i] = Role::OxoCenter;
        }
    }

    for (std::size_t type = 0; type < bondTypes_.size(); ++type) {
        auto &bond = bondTypes_[type];
        const Role a = roles[bond.source], b = roles[bond.target.site];
        const bool saltContact = a != Role::Other && b != Role::Other
                              && (a == Role::SaltMetal || b == Role::SaltMetal);
        bond.enabledByDefault = !saltContact && !bond.extendedRange;
        const auto choice = bondOverrides_.find({bond.source, bond.target});
        bondTypeEnabled_.push_back(choice == bondOverrides_.end() ? bond.enabledByDefault : choice->second);
    }
    if (std::find(bondTypeEnabled_.begin(), bondTypeEnabled_.end(), false) != bondTypeEnabled_.end()) {
        rebuildActiveAdjacency();
    }
}

const std::vector<std::size_t> &CrystalModel::atomTypeRepresentatives() const { return atomTypeRepresentatives_; }
std::size_t CrystalModel::atomType(std::size_t site) const { return atomTypeBySite_.at(site); }
const std::vector<BondType> &CrystalModel::bondTypes() const { return bondTypes_; }
bool CrystalModel::bondTypeEnabled(std::size_t type) const { return bondTypeEnabled_.at(type); }

std::vector<FreeCoordinate> CrystalModel::freeCoordinates(std::size_t site) const
{
    // An allowed displacement is fixed by every rotation in the site stabilizer.
    std::vector<Coordinates> rows;
    for (const auto &mapping : symmetryMappings_) {
        if (mapping.images.at(site).site == site) {
            for (int i = 0; i < 3; ++i) {
                Coordinates row{};
                for (int j = 0; j < 3; ++j) {
                    row[j] = mapping.rotation[i][j] - (i == j);
                }
                rows.push_back(row);
            }
        }
    }
    std::vector<std::size_t> pivots;
    for (std::size_t col = 0; col < 3; ++col) {
        const auto rank = pivots.size();
        auto pivot = std::find_if(rows.begin() + rank, rows.end(), [col](const auto &r) {
            return std::abs(r[col]) > 1e-10;
        });
        if (pivot == rows.end()) continue;
        std::swap(rows[rank], *pivot);
        const double scale = rows[rank][col];
        for (auto &v : rows[rank]) v /= scale;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (i == rank) continue;
            const double factor = rows[i][col];
            for (int j = 0; j < 3; ++j) rows[i][j] -= factor * rows[rank][j];
        }
        pivots.push_back(col);
    }
    std::vector<FreeCoordinate> result;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        if (std::find(pivots.begin(), pivots.end(), axis) != pivots.end()) continue;
        Coordinates direction{};
        direction[axis] = 1;
        for (std::size_t i = 0; i < pivots.size(); ++i) {
            if (std::abs(rows[i][axis]) > 1e-10) direction[pivots[i]] = -rows[i][axis];
        }
        result.push_back({axis, direction});
    }
    return result;
}

CellOffset CrystalModel::moveOrbit(std::size_t site, const Coordinates &parameterChanges)
{
    Coordinates delta{};
    for (const auto &coord : freeCoordinates(site)) {
        for (int i = 0; i < 3; ++i) delta[i] += parameterChanges[coord.axis] * coord.direction[i];
    }
    std::map<std::size_t, Coordinates> moved{{site, delta}};
    for (const auto &mapping : symmetryMappings_) {
        const auto target = mapping.images[site].site;
        if (target >= sites_.size() || moved.count(target)) continue;
        Coordinates displacement{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) displacement[i] += mapping.rotation[i][j] * delta[j];
        moved.emplace(target, displacement);
    }
    std::vector<CellOffset> wraps(sites_.size());
    for (auto &[index, position] : moved) {
        for (int i = 0; i < 3; ++i) {
            double value = sites_[index].fractional[i] + position[i];
            if (std::abs(value - std::round(value)) < 1e-12) value = std::round(value);
            wraps[index][i] = static_cast<int>(std::floor(value));
            position[i] = value - wraps[index][i];
        }
    }
    // Merging two orbit members would change the Wyckoff multiplicity and graph.
    for (auto first = moved.begin(); first != moved.end(); ++first) {
        for (auto other = moved.begin(); other != first; ++other) {
            bool coincident = true;
            for (int i = 0; i < 3 && coincident; ++i) {
                const auto distance = first->second[i] - other->second[i];
                coincident = std::abs(std::remainder(distance, 1.0)) <= 1e-6;
            }
            if (coincident) throw std::domain_error("Coincident sites");
        }
    }
    for (const auto &[index, position] : moved) sites_[index].fractional = position;
    // Re-label periodic images in the new cell representatives, including disabled bonds.
    for (auto &mapping : symmetryMappings_) {
        for (std::size_t i = 0; i < sites_.size(); ++i) {
            auto &image = mapping.images[i];
            if (image.site >= sites_.size()) continue;
            for (int a = 0; a < 3; ++a) {
                image.cell[a] += wraps[image.site][a];
                for (int b = 0; b < 3; ++b) image.cell[a] -= mapping.rotation[a][b] * wraps[i][b];
            }
        }
    }
    const auto rebase = [&](std::size_t source, AtomImage &target) {
        for (int i = 0; i < 3; ++i) target.cell[i] += wraps[target.site][i] - wraps[source][i];
    };
    if (!bondOverrides_.empty() && std::any_of(wraps.begin(), wraps.end(), [](CellOffset w) { return w != CellOffset{}; })) {
        decltype(bondOverrides_) shifted;
        for (const auto &[edge, enabled] : bondOverrides_) {
            auto [source, target] = edge;
            rebase(source, target);
            shifted.emplace(std::make_pair(source, target), enabled);
        }
        bondOverrides_.swap(shifted);
    }
    for (auto &edges : bondsByType_)
        for (auto &[source, target] : edges) rebase(source, target);
    for (auto &bond : bondTypes_) {
        rebase(bond.source, bond.target);
        Coordinates difference{};
        for (int i = 0; i < 3; ++i)
            difference[i] = sites_[bond.target.site].fractional[i] + bond.target.cell[i] - sites_[bond.source].fractional[i];
        const auto d = cell_.cartesian(difference);
        bond.distance = std::hypot(d[0], d[1], d[2]);
    }
    rebuildActiveAdjacency();
    return wraps[site];
}

static std::string chemicalFormula(const std::vector<AtomSite> &sites,
                                   const std::vector<std::size_t> &members, bool reduce)
{
    std::map<int, long double> counts;
    std::vector<int> order;
    for (const auto index : members) {
        const auto &site = sites[index];
        if (counts.emplace(site.atomicNumber, 0).second) {
            order.push_back(site.atomicNumber);
        }
        counts[site.atomicNumber] += site.occupancy;
    }
    std::stable_partition(order.begin(), order.end(), [](int z) { return gemmi::Element(z).is_metal(); });
    if (reduce && order.size() == 1) {
        return gemmi::Element(order.front()).name();
    }
    // Lift decimal occupancies to a common integer scale before taking the gcd.
    for (long double scale = 1; reduce && scale <= 1e12L; scale *= 10) {
        long long divisor = 0;
        for (int z : order) {
            const long double amount = counts.at(z) * scale;
            const auto rounded = std::llround(amount);
            const auto tolerance = std::min(0.001L, 8 * std::numeric_limits<double>::epsilon() * amount);
            if (rounded <= 0 || std::abs(amount - rounded) > tolerance) {
                divisor = 0;
                break;
            }
            divisor = std::gcd(divisor, rounded);
        }
        if (divisor > 0) {
            std::string formula;
            for (int z : order) {
                formula += gemmi::Element(z).name();
                const auto coefficient = std::llround(counts.at(z) * scale) / divisor;
                if (coefficient != 1) {
                    formula += std::to_string(coefficient);
                }
            }
            return formula;
        }
    }
    std::ostringstream formula;
    for (int z : order) {
        formula << gemmi::Element(z).name();
        if (counts.at(z) != 1) {
            formula << counts.at(z);
        }
    }
    return formula.str();
}

std::string CrystalModel::reducedFormula() const
{
    std::vector<std::size_t> members(sites_.size());
    std::iota(members.begin(), members.end(), std::size_t{0});
    return chemicalFormula(sites_, members, true);
}

void CrystalModel::setBondTypeEnabled(std::size_t type, bool enabled)
{
    const auto &bond = bondTypes_.at(type);
    bondOverrides_[{bond.source, bond.target}] = enabled;
    bondTypeEnabled_.at(type) = enabled;
    if (bondFilterActive_) {
        rebuildActiveAdjacency();
    }
}

void CrystalModel::setBondFilterActive(bool active)
{
    if (bondFilterActive_ != active) {
        bondFilterActive_ = active;
        rebuildActiveAdjacency();
    }
}

void CrystalModel::rebuildActiveAdjacency()
{
    for (auto &neighbors : adjacency_) {
        neighbors.clear();
    }
    for (std::size_t type = 0; type < bondsByType_.size(); ++type) {
        if (bondFilterActive_ && !bondTypeEnabled_[type]) {
            continue;
        }
        for (const auto &[source, target] : bondsByType_[type]) {
            adjacency_[source].push_back(target);
            const auto &offset = target.cell;
            adjacency_[target.site].push_back({source, {-offset[0], -offset[1], -offset[2]}});
        }
    }
}

std::vector<PeriodicComponent> CrystalModel::periodicComponents() const
{
    auto components = crystal::periodicComponents(adjacency_);
    for (auto &component : components) {
        // 按原位点编号恢复元素出现顺序。大小为 n 的分量在此额外花费 O(n log n) 排序。
        std::sort(component.sites.begin(), component.sites.end());
        // 离散基团保留完整组成。无限分量只取各元素的最简比例，计数时考虑占位率。
        component.formula = chemicalFormula(sites_, component.sites, component.dimension > 0);
    }
    return components;
}

std::vector<std::size_t> CrystalModel::coordinationShells(AtomImage origin, int maxShell) const
{
    if (maxShell <= 0) return {};
    const auto graph = neighborhood(origin, maxShell, std::numeric_limits<std::size_t>::max());
    std::vector<std::size_t> counts(maxShell, 0);
    for (std::size_t i = 1; i < graph.layerEnds.size(); ++i)
        counts[i - 1] = graph.layerEnds[i] - graph.layerEnds[i - 1];
    return counts;
}

Neighborhood CrystalModel::neighborhood(AtomImage origin, int maxDepth, std::size_t atomLimit) const
{
    // 按实际原子像去重。atoms 兼作 BFS 队列，layerEnds 保存每层末尾的后一位置。
    Neighborhood result{{origin}, {1}};
    std::unordered_set<AtomImage, ImageHash> visited{origin};
    std::size_t first = 0;
    for (int depth = 0; depth < maxDepth; ++depth) {
        // 先固定本层的区间 [first, end)，本轮追加的原子留到下一轮展开。
        const auto end = result.atoms.size();
        for (auto i = first; i < end; ++i) {
            const auto current = result.atoms[i];
            for (const AtomImage &relative : neighbors(current.site)) {
                const AtomImage neighbor = translated(relative, current.cell);
                if (visited.insert(neighbor).second) {
                    if (result.atoms.size() >= atomLimit) {
                        // 上限落在下一层中间时，撤回该层已追加的原子，保证展示的每层都完整。
                        result.atoms.resize(end);
                        result.atomLimitReached = true;
                        return result;
                    }
                    result.atoms.push_back(neighbor);
                }
            }
        }
        if (result.atoms.size() == end) break;
        result.layerEnds.push_back(result.atoms.size());
        first = end;
    }
    return result;
}

// 找一个经过指定原子像 origin 的最短简单环。删去 origin 后，环被拆成连接两个不同近邻的路径。
// 因此可以让所有近邻同时出发，在同一轮 BFS 中寻找不同分支的相遇边。
// 若访问 N 个原子像、扫描 M 个邻接项，哈希操作均摊常数时间时，搜索期望时间 O(N+M)，辅助空间 O(N)。
std::vector<AtomImage> CrystalModel::shortestRing(AtomImage origin, int maxRingSize) const
{
    // 无向简单环至少需要三个顶点。空返回值表示在给定长度上限内没有找到环。
    if (maxRingSize < 3) {
        return {};
    }

    struct Visit {
        AtomImage parent;  // 首次到达本顶点时的前驱，供回溯使用。
        AtomImage branch;  // 从 origin 出发的第一步走到哪个近邻，作为整条分支的标识。
        int distance;      // 从 origin 算起的边数，所以各个 BFS 源的初始距离都是 1。
    };
    // 例如 A(0,0,0) 和 A(1,0,0) 是两个顶点。只按位点编号去重会把跨胞路径误判为闭环。
    std::unordered_map<AtomImage, Visit, ImageHash> visits;
    std::queue<AtomImage> frontier;
    // 先放入全部源，再开始出队。FIFO 顺序保证距离较小的层先展开。
    for (const auto &relative : neighbors(origin.site)) {
        const auto neighbor = translated(relative, origin.cell);
        // emplace 返回值的 second 表示本次是否成功插入，重复出现的近邻只入队一次。
        if (!(neighbor == origin) && visits.emplace(neighbor, Visit{origin, neighbor, 1}).second) {
            frontier.push(neighbor);
        }
    }

    std::vector<AtomImage> ring;
    // 初始值是允许的最大环长。找到候选后用它的长度收紧后续搜索范围。
    int bestSize = maxRingSize;
    while (!frontier.empty()) {
        const auto current = frontier.front();
        frontier.pop();
        const Visit currentVisit = visits.at(current);
        for (const auto &relative : neighbors(current.site)) {
            const auto neighbor = translated(relative, current.cell);
            // 禁止从近邻沿原边退回起点，否则分支可以经 origin 互通，无法保证环是简单环。
            if (neighbor == origin) {
                continue;
            }
            const auto found = visits.find(neighbor);
            if (found == visits.end()) {
                // 长度为 L 的环上，沿较短的一侧从起点到任意顶点最多走 floor(L/2) 步。
                // 达到这一层后仍需检查已访问的邻居（例如五元环的两个第 2 层顶点之间的边）。
                if (currentVisit.distance < bestSize / 2) {
                    // 首次到达时继承分支，只保留一个最短前驱就足以找出一个最短环。
                    visits.emplace(neighbor, Visit{current, currentVisit.branch, currentVisit.distance + 1});
                    frontier.push(neighbor);
                }
                continue;
            }
            const Visit &neighborVisit = found->second;
            // 两条不同分支的树路径只在 origin 相交。加上 current → neighbor 这条边即可闭环。
            // 例如两端距离为 2 和 3，环长就是 2 + 1 + 3 = 6。
            const int size = currentVisit.distance + neighborVisit.distance + 1;
            // 同分支的回路可能绕开起点。第一次允许恰好达到上限，此后只用更短的环替换答案。
            if (currentVisit.branch == neighborVisit.branch || size > bestSize
                || (size == bestSize && !ring.empty())) {
                continue;
            }

            // 同一层内可能先遇到通向下一层的边，再遇到更短的同层边，因此首次相遇后继续搜索。
            bestSize = size;
            ring.clear();
            // 左半段沿父指针从 current 走回 origin，加入起点后反转为 origin → … → current。
            for (auto image = current; !(image == origin); image = visits.at(image).parent) {
                ring.push_back(image);
            }
            ring.push_back(origin);
            std::reverse(ring.begin(), ring.end());
            // 右半段直接按 neighbor → … → 起点的近邻追加。末顶点与起点相连，起点只存一次。
            for (auto image = neighbor; !(image == origin); image = visits.at(image).parent) {
                ring.push_back(image);
            }
        }
    }
    return ring;
}

std::vector<std::vector<AtomImage>> CrystalModel::equivalentShortestRings(AtomImage origin, int maxRingSize) const
{
    return equivalentRings(origin, shortestRing(origin, maxRingSize));
}

RingFamily CrystalModel::equivalentRings(AtomImage origin, const Ring &seed) const
{
    if (seed.empty()) {
        return {};
    }
    std::vector<Ring> rings;
    std::set<Ring> seen;
    const auto addPlacements = [&](const Ring &image) {
        // 环上可能有多个与起点同编号的周期像。逐个尝试把它平移到 origin，并同步平移整个环。
        for (std::size_t start = 0; start < image.size(); ++start) {
            if (image[start].site != origin.site) {
                continue;
            }
            CellOffset shift = origin.cell;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                shift[axis] -= image[start].cell[axis];
            }
            Ring placed;
            placed.reserve(image.size());
            for (std::size_t i = 0; i < image.size(); ++i) {
                placed.push_back(translated(image[(start + i) % image.size()], shift));
            }
            // 固定起点后，无向环还有正反两种写法。把较小的相邻顶点排在前面，方便用集合去重。
            if (placed.back() < placed[1]) {
                std::reverse(placed.begin() + 1, placed.end());
            }
            if (seen.insert(placed).second) {
                rings.push_back(std::move(placed));
            }
        }
    };
    addPlacements(seed);
    for (const auto &mapping : symmetryMappings_) {
        // 先对整条环应用同一个空间群操作，再逐边核对当前筛选后的邻接表。
        Ring image;
        image.reserve(seed.size());
        for (auto vertex : seed) {
            image.push_back(mapping.apply(vertex));
        }
        bool valid = true;
        for (std::size_t i = 0; i < image.size(); ++i) {
            const auto &source = image[i];
            auto target = image[(i + 1) % image.size()];
            if (source.site >= sites_.size()) {
                valid = false;
                break;
            }
            for (std::size_t axis = 0; axis < 3; ++axis) {
                target.cell[axis] -= source.cell[axis];
            }
            const auto &edges = neighbors(source.site);
            if (std::find(edges.begin(), edges.end(), target) == edges.end()) {
                valid = false;
                break;
            }
        }
        if (valid) {
            addPlacements(image);
        }
    }
    return rings;
}

std::vector<RingFamily> CrystalModel::shortestRingFamilies(AtomImage origin, int maxRingSize) const
{
    // 界面需要全部最短环。第一遍多源 BFS 只负责确定目标长度 L。
    const int length = static_cast<int>(shortestRing(origin, maxRingSize).size());
    if (length == 0) {
        return {};
    }

    // 用上述半环长界限截取有限邻域 ball，避免在无限周期图中枚举路径。
    std::unordered_set<AtomImage, ImageHash> ball{origin};
    std::vector<AtomImage> layer{origin};
    for (int depth = 0; depth < length / 2; ++depth) {
        std::vector<AtomImage> next;
        for (const auto &vertex : layer) {
            for (auto edge : neighbors(vertex.site)) {
                auto image = translated(edge, vertex.cell);
                if (ball.insert(image).second) {
                    next.push_back(image);
                }
            }
        }
        layer.swap(next);
    }
    // 后续搜索禁止经过起点。ends 存放原来与起点直接相连的所有不同原子像。
    ball.erase(origin);
    std::vector<AtomImage> ends;
    for (auto edge : neighbors(origin.site)) {
        ends.push_back(translated(edge, origin.cell));
    }
    std::sort(ends.begin(), ends.end());
    ends.erase(std::unique(ends.begin(), ends.end()), ends.end());

    // 去掉起点及其两条关联边，最短环对应两个近邻间长度为 L-2 的最短路径。
    // 若存在更短路径，接回起点就能得到更短的环，与 L 最小矛盾。
    struct Visit {
        int distance;
        std::vector<AtomImage> parents;
    };
    std::set<Ring> remaining;
    for (std::size_t first = 0; first + 1 < ends.size(); ++first) {
        // 每个起始近邻只做一次 BFS，就能同时得到它到其余近邻的最短距离。
        std::unordered_map<AtomImage, Visit, ImageHash> visits{{ends[first], {0, {}}}};
        std::queue<AtomImage> queue;
        queue.push(ends[first]);
        while (!queue.empty()) {
            const auto vertex = queue.front();
            queue.pop();
            const int distance = visits.at(vertex).distance + 1;
            for (auto edge : neighbors(vertex.site)) {
                const auto image = translated(edge, vertex.cell);
                if (!ball.count(image)) {
                    continue;
                }
                auto [it, fresh] = visits.try_emplace(image, Visit{distance, {}});
                // 顶点只入队一次，但所有同样短的前驱都要保存，否则会遗漏等长环。
                if (it->second.distance == distance) {
                    it->second.parents.push_back(vertex);
                }
                if (fresh && distance < length - 2) {
                    queue.push(image);
                }
            }
        }
        Ring path;
        // 递归沿前驱回溯，每步距离减 1，不会形成循环。每次返回前弹栈，供下一条路径复用。
        const auto trace = [&](auto &self, AtomImage vertex) -> void {
            path.push_back(vertex);
            if (vertex == ends[first]) {
                Ring ring{origin};
                ring.insert(ring.end(), path.rbegin(), path.rend());
                remaining.insert(std::move(ring));
            } else {
                for (auto parent : visits.at(vertex).parents) {
                    self(self, parent);
                }
            }
            path.pop_back();
        };
        // 只枚举 first < last 的无序近邻对，避免把反向遍历重复计算。
        for (std::size_t last = first + 1; last < ends.size(); ++last) {
            const auto found = visits.find(ends[last]);
            if (found != visits.end() && found->second.distance == length - 2) {
                trace(trace, ends[last]);
            }
        }
    }

    std::vector<RingFamily> families;
    while (!remaining.empty()) {
        // 每次取一个未归类的环作为种子，移走它的全部等效环。剩下的等长环属于其他环族。
        auto orbit = equivalentRings(origin, *remaining.begin());
        auto &family = families.emplace_back();
        for (auto &ring : orbit) {
            if (remaining.erase(ring)) {
                family.push_back(std::move(ring));
            }
        }
    }
    return families;
}

}
