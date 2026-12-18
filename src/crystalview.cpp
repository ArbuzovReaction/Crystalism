#include "crystalview.h"

#include <QMouseEvent>
#include <QPainter>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

using namespace crystal;

namespace {

constexpr double atomRadiusFraction = 0.4;

Coordinates centeredFractional(const CrystalModel &model, const AtomImage &image)
{
    auto position = model.sites()[image.site].fractional;
    for (std::size_t axis = 0; axis < position.size(); ++axis) {
        position[axis] += image.cell[axis] - .5;
    }
    return position;
}

bool insideCell(const Coordinates &position)
{
    return std::all_of(position.begin(), position.end(), [](double component) {
        return std::abs(component) <= .5 + 1e-8;
    });
}

Coordinates cellCorner(std::size_t corner)
{
    return {(corner & 1) ? .5 : -.5, (corner & 2) ? .5 : -.5, (corner & 4) ? .5 : -.5};
}

}

QColor elementColor(int atomicNumber)
{
    switch (atomicNumber) {
    case 1: return QColor("#e2e8f0");
    case 6: return QColor("#73b4fc");
    case 7: return QColor("#5a72df");
    case 8: return QColor("#f17770");
    case 11: return QColor("#c7a3ff");
    case 16: return QColor("#e6bd46");
    case 17: return QColor("#70dfad");
    default: return QColor::fromHsv((atomicNumber * 137) % 360, 125, 220);
    }
}

CrystalView::CrystalView(QWidget *parent) : QWidget(parent)
{
    setMinimumSize(360, 350);
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
    setCursor(Qt::OpenHandCursor);
    setAccessibleName(QStringLiteral("三维晶胞视图"));
    resetCamera();
}

void CrystalView::setModel(const CrystalModel &model)
{
    neighborhood_.clear();
    measurement_ = Measurement::None;
    measurementAtoms_.clear();
    model_ = &model;
    atomTypeVisible_.assign(model.atomTypeRepresentatives().size(), true);
    const auto &lengths = model.cell().lengths();
    cellScale_ = *std::max_element(lengths.begin(), lengths.end());
    atomRadii_.clear();
    atomRadii_.reserve(model.sites().size());
    for (const auto &site : model.sites()) {
        atomRadii_.push_back(atomRadiusFraction * covalentRadius(site.atomicNumber) / cellScale_);
    }
    if (selected_) {
        setSelection(std::nullopt);
    } else {
        setHighlightedRing({});
    }
}

void CrystalView::clearModel()
{
    neighborhood_.clear();
    measurement_ = Measurement::None;
    measurementAtoms_.clear();
    model_ = nullptr;
    selected_.reset();
    highlightedRing_.clear();
    atomRadii_.clear();
    atomTypeVisible_.clear();
    rebuildScene();
    update();
}

void CrystalView::selectSite(int site)
{
    pickAtom({static_cast<std::size_t>(site), {}});
}

void CrystalView::beginMeasurement(Measurement mode)
{
    neighborhood_.clear();
    measurement_ = mode;
    measurementAtoms_.clear();
    selected_.reset();
    setHighlightedRing({});
    emit selectionChanged();
}

void CrystalView::pickAtom(AtomImage image)
{
    if (measurement_ == Measurement::None) {
        measurementAtoms_.clear();
        setSelection(image);
        return;
    }
    if (std::find(measurementAtoms_.begin(), measurementAtoms_.end(), image) != measurementAtoms_.end()) {
        return;
    }
    measurementAtoms_.push_back(image);
    if (measurementAtoms_.size() == (measurement_ == Measurement::Distance ? 2u : 3u)) {
        measurement_ = Measurement::None;
    }
    rebuildScene();
    update();
    emit measurementAtomPicked(measurement_ == Measurement::None);
}

const std::optional<AtomImage> &CrystalView::selectedAtom() const
{
    return selected_;
}

void CrystalView::setSelection(std::optional<AtomImage> image)
{
    if (selected_ == image) {
        return;
    }
    selected_ = image;
    setHighlightedRing({});
    emit selectionChanged();
}

void CrystalView::setHighlightedRing(std::vector<AtomImage> ring)
{
    highlightedRing_ = std::move(ring);
    if (!highlightedRing_.empty()) {
        zoom_ = std::min(zoom_, 1.0);
    }
    rebuildScene();
    update();
}

std::size_t CrystalView::setNeighborhood(std::vector<AtomImage> atoms)
{
    neighborhood_ = std::move(atoms);
    rebuildScene();
    update();
    return connections_.size();
}

void CrystalView::updateFitScale()
{
    fitScale_ = 0.54;
    qreal cellRadius = 0;
    for (std::size_t corner = 0; corner < 8; ++corner) {
        cellRadius = std::max(cellRadius, static_cast<qreal>(cellPosition(cellCorner(corner)).length()));
    }
    qreal radius = cellRadius;
    for (std::size_t index = 0; index < positions_.size(); ++index) {
        radius = std::max(radius, positions_[index].length() + atomRadii_[images_[index].site]);
    }
    for (const auto &face : polyhedronFaces_) {
        for (const auto &vertex : face) {
            radius = std::max(radius, static_cast<qreal>(vertex.length()));
        }
    }
    if (radius > 0) {
        fitScale_ = std::min(fitScale_, 0.468 / radius);
    }
}

void CrystalView::setShowAtoms(bool show)
{
    showAtoms_ = show;
    update();
}

void CrystalView::setAtomTypeVisible(std::size_t type, bool visible)
{
    atomTypeVisible_.at(type) = visible;
    update();
}

void CrystalView::refreshConnections()
{
    setHighlightedRing({});
    if (showExternalNeighbors_ && selected_ && !insideCell(centeredFractional(*model_, *selected_))) {
        const bool attached = std::any_of(connections_.begin(), connections_.end(), [this](const Connection &edge) {
            return images_[edge.target] == *selected_;
        });
        if (!attached) {
            setSelection(std::nullopt);
        }
    }
}

bool CrystalView::atomVisible(std::size_t index) const
{
    return !neighborhood_.empty() || (showAtoms_ && atomTypeVisible_[model_->atomType(images_[index].site)]);
}

void CrystalView::setShowConnections(bool show)
{
    showConnections_ = show;
    update();
}

void CrystalView::setShowLabels(bool show)
{
    showLabels_ = show;
    update();
}

void CrystalView::setShowCellFrame(bool show)
{
    showCellFrame_ = show;
    update();
}

void CrystalView::setShowExternalNeighbors(bool show)
{
    if (showExternalNeighbors_ == show) {
        return;
    }
    showExternalNeighbors_ = show;
    if (!show && selected_ && !insideCell(centeredFractional(*model_, *selected_))) {
        setSelection(std::nullopt);
        return;
    }
    if (show) {
        zoom_ = std::min(zoom_, 1.0);
    }
    if (model_) {
        rebuildScene();
        update();
    }
}

void CrystalView::setShowPolyhedra(bool show)
{
    showPolyhedra_ = show;
    refreshPolyhedra();
    updateFitScale();
    update();
}

void CrystalView::setRotationSensitivity(double degreesPerPixel)
{
    rotationSensitivity_ = static_cast<float>(degreesPerPixel);
}

void CrystalView::resetCamera()
{
    orientation_ = QQuaternion::fromAxisAndAngle(1, 0, 0, 24.0f)
                 * QQuaternion::fromAxisAndAngle(0, 1, 0, -32.0f);
    zoom_ = 1.0;
    update();
}

void CrystalView::viewAlongAxis(std::size_t axis, bool reciprocal)
{
    if (!model_ || axis >= 3) {
        return;
    }
    const std::array<QVector3D, 3> basis{cellPosition({1, 0, 0}).normalized(),
                                         cellPosition({0, 1, 0}).normalized(),
                                         cellPosition({0, 0, 1}).normalized()};
    const auto direction = reciprocal
        ? QVector3D::crossProduct(basis[(axis + 1) % 3], basis[(axis + 2) % 3]).normalized()
        : basis[axis];
    const auto up = basis[axis == 2 ? 1 : 2];
    orientation_ = QQuaternion::fromDirection(direction, up).conjugated().normalized();
    update();
}

void CrystalView::appendCellImages()
{
    for (std::size_t site = 0; site < model_->sites().size(); ++site) {
        const auto &position = model_->sites()[site].fractional;
        for (int cellX = 0; cellX <= (position[0] == 0); ++cellX) {
            for (int cellY = 0; cellY <= (position[1] == 0); ++cellY) {
                for (int cellZ = 0; cellZ <= (position[2] == 0); ++cellZ) {
                    const AtomImage image{site, {cellX, cellY, cellZ}};
                    images_.push_back(image);
                }
            }
        }
    }
}

void CrystalView::rebuildScene()
{
    images_.clear();
    positions_.clear();
    measurementIndices_.clear();
    connections_.clear();
    if (!model_) {
        frameEdges_.clear();
        polyhedronFaces_.clear();
        baseImageCount_ = 0;
        return;
    }
    if (neighborhood_.empty()) appendCellImages();
    else images_ = neighborhood_;
    for (const auto &atom : images_) positions_.push_back(positionOf(atom));
    baseImageCount_ = images_.size();
    using ImageKey = std::pair<std::size_t, CellOffset>;
    std::map<ImageKey, std::size_t> imageIndices;
    for (std::size_t index = 0; index < baseImageCount_; ++index) {
        imageIndices.emplace(ImageKey{images_[index].site, images_[index].cell}, index);
    }
    for (std::size_t source = 0; source < baseImageCount_; ++source) {
        for (AtomImage target : model_->neighbors(images_[source].site)) {
            for (std::size_t axis = 0; axis < target.cell.size(); ++axis) {
                target.cell[axis] += images_[source].cell[axis];
            }
            const ImageKey key{target.site, target.cell};
            auto match = imageIndices.find(key);
            if (match == imageIndices.end() && showExternalNeighbors_ && neighborhood_.empty()) {
                match = imageIndices.emplace(key, images_.size()).first;
                images_.push_back(target);
                positions_.push_back(positionOf(target));
            }
            if (match != imageIndices.end() && match->second > source) {
                connections_.push_back({source, match->second});
            }
        }
    }
    if (selected_) {
        addImage(*selected_);
    }
    for (const auto &atom : measurementAtoms_) {
        measurementIndices_.push_back(addImage(atom));
    }
    for (std::size_t index = 0; index < highlightedRing_.size(); ++index) {
        const auto source = addImage(highlightedRing_[index]);
        const auto target = addImage(highlightedRing_[(index + 1) % highlightedRing_.size()]);
        const auto match = std::find_if(connections_.begin(), connections_.end(),
                                       [source, target](const Connection &connection) {
            return (connection.source == source && connection.target == target)
                || (connection.source == target && connection.target == source);
        });
        if (match == connections_.end()) {
            connections_.push_back({source, target, true});
        } else {
            match->onRing = true;
        }
    }
    rebuildFrameEdges();
    refreshPolyhedra();
    updateFitScale();
}

void CrystalView::rebuildFrameEdges()
{
    frameEdges_.clear();
    std::vector<Coordinates> fractional;
    for (const auto &image : images_) {
        fractional.push_back(centeredFractional(*model_, image));
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto axisBit = 1u << axis;
        for (std::size_t corner = 0; corner < 8; ++corner) {
            if (corner & axisBit) {
                continue;
            }
            FrameEdge edge{corner, corner | axisBit, {}, {}};
            const auto start = cellCorner(corner);
            const auto onLine = [&](std::size_t atom) {
                for (std::size_t i = 0; i < 3; ++i) {
                    if (i != axis && std::abs(fractional[atom][i] - start[i]) > 1e-8) {
                        return false;
                    }
                }
                return true;
            };
            for (std::size_t i = 0; i < fractional.size(); ++i) {
                const double t = fractional[i][axis] - start[axis];
                if (t >= -1e-8 && t <= 1 + 1e-8 && onLine(i)) {
                    edge.incidentAtoms.emplace_back(i, t);
                }
            }
            for (const auto &bond : connections_) {
                if (onLine(bond.source) && onLine(bond.target)) {
                    const auto [lo, hi] = std::minmax(fractional[bond.source][axis], fractional[bond.target][axis]);
                    const double first = std::max(0., lo - start[axis]);
                    const double last = std::min(1., hi - start[axis]);
                    if (first < last) {
                        edge.bondIntervals.emplace_back(first, last);
                    }
                }
            }
            frameEdges_.push_back(std::move(edge));
        }
    }
}

std::size_t CrystalView::addImage(const AtomImage &image)
{
    const auto match = std::find(images_.begin(), images_.end(), image);
    if (match != images_.end()) {
        return std::distance(images_.begin(), match);
    }
    images_.push_back(image);
    positions_.push_back(positionOf(image));
    return images_.size() - 1;
}

QVector3D CrystalView::positionOf(const AtomImage &image) const
{
    return cellPosition(centeredFractional(*model_, image));
}

QVector3D CrystalView::cellPosition(const Coordinates &centered) const
{
    const auto point = model_->cell().cartesian(centered);
    return {static_cast<float>(point[0] / cellScale_), static_cast<float>(point[1] / cellScale_),
            static_cast<float>(point[2] / cellScale_)};
}

void CrystalView::refreshPolyhedra()
{
    polyhedronFaces_.clear();
    if (!showPolyhedra_ || !model_ || !neighborhood_.empty()) {
        return;
    }
    if (selected_) {
        addPolyhedron(*selected_, false);
        return;
    }
    for (std::size_t index = 0; index < baseImageCount_; ++index) {
        const auto &image = images_[index];
        if (model_->sites()[image.site].atomicNumber == 11) {
            addPolyhedron(image, true);
        }
    }
}

void CrystalView::addPolyhedron(const AtomImage &center, bool restrictToCell)
{
    const auto centerPosition = positionOf(center);
    if (model_->neighbors(center.site).size() > 16) {
        return;
    }
    std::vector<QVector3D> vertices;
    for (AtomImage neighbor : model_->neighbors(center.site)) {
        for (std::size_t axis = 0; axis < neighbor.cell.size(); ++axis) {
            neighbor.cell[axis] += center.cell[axis];
        }
        const auto fractional = centeredFractional(*model_, neighbor);
        if (!restrictToCell || insideCell(fractional)) {
            vertices.push_back(cellPosition(fractional));
        }
    }
    // Positions are divided by the longest cell edge, so this is about 0.001 angstrom in a 10 angstrom cell.
    constexpr float planeTolerance = 1e-4f;
    std::set<std::vector<std::size_t>> seen;
    for (std::size_t first = 0; first < vertices.size(); ++first) {
        for (std::size_t second = first + 1; second < vertices.size(); ++second) {
            for (std::size_t third = second + 1; third < vertices.size(); ++third) {
                const auto normal = QVector3D::crossProduct(vertices[second] - vertices[first],
                                                           vertices[third] - vertices[first]).normalized();
                if (normal.isNull()) {
                    continue;
                }
                bool positive = false;
                bool negative = false;
                std::vector<std::size_t> corners;
                for (std::size_t other = 0; other < vertices.size(); ++other) {
                    const auto side = QVector3D::dotProduct(normal, vertices[other] - vertices[first]);
                    if (other == first || other == second || other == third || std::abs(side) <= planeTolerance) {
                        corners.push_back(other);
                    } else {
                        (side > 0 ? positive : negative) = true;
                    }
                }
                if (positive && negative) {
                    continue;
                }
                // Neighbors outside the cell are missing here. Skip cuts through the center that they leave open.
                if (restrictToCell
                    && std::abs(QVector3D::dotProduct(normal, centerPosition - vertices[first])) <= planeTolerance) {
                    continue;
                }
                // A cube face has four corners, and every three of them lead to the same polygon.
                if (!seen.insert(corners).second) {
                    continue;
                }
                QVector3D middle;
                for (const auto corner : corners) {
                    middle += vertices[corner] / static_cast<float>(corners.size());
                }
                const auto right = (vertices[first] - middle).normalized();
                const auto up = QVector3D::crossProduct(normal, right);
                const auto angle = [&](std::size_t corner) {
                    const auto offset = vertices[corner] - middle;
                    return std::atan2(QVector3D::dotProduct(offset, up), QVector3D::dotProduct(offset, right));
                };
                std::sort(corners.begin(), corners.end(), [&](std::size_t left, std::size_t other) {
                    return angle(left) < angle(other);
                });
                auto &face = polyhedronFaces_.emplace_back();
                for (const auto corner : corners) {
                    face.push_back(vertices[corner]);
                }
            }
        }
    }
}

qreal CrystalView::viewScale() const
{
    return std::min(width(), height()) * fitScale_ * zoom_;
}

QPointF CrystalView::project(const QVector3D &point) const
{
    return QPointF(width() * 0.5, height() * 0.49) + QPointF(point.x(), -point.y()) * viewScale();
}

std::vector<CrystalView::ProjectedAtom> CrystalView::projectedAtoms(const QQuaternion &rotation) const
{
    std::vector<ProjectedAtom> atoms;
    atoms.reserve(positions_.size());
    const qreal scale = viewScale();
    for (std::size_t index = 0; index < positions_.size(); ++index) {
        const QVector3D point = rotation.rotatedVector(positions_[index]);
        atoms.push_back({project(point), point.z(), atomRadii_[images_[index].site] * scale});
    }
    return atoms;
}

void CrystalView::paintEvent(QPaintEvent *)
{
    const auto &rotation = orientation_;
    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing);
    QRadialGradient background(rect().center(), std::max(width(), height()) * 0.65);
    background.setColorAt(0, QColor("#f7fbfe"));
    background.setColorAt(1, QColor("#dce8f1"));
    painter.fillRect(rect(), background);

    painter.setPen(QColor("#afc2d3"));
    for (int gridX = 16; gridX < width(); gridX += 24) {
        for (int gridY = 16; gridY < height(); gridY += 24) {
            painter.drawPoint(gridX, gridY);
        }
    }

    const auto atoms = projectedAtoms(rotation);
    enum class DrawKind { Face, Connection, Atom };
    struct DrawItem {
        qreal depth;
        std::size_t index;
        DrawKind kind;
    };
    enum class Stroke { Frame, Bond, Ring, MeasuredBond, Guide };
    struct LineSegment {
        QLineF line;
        Stroke stroke;
    };
    std::vector<DrawItem> drawOrder;
    std::vector<LineSegment> segments;
    std::vector<QPolygonF> projectedFaces;
    projectedFaces.reserve(polyhedronFaces_.size());
    for (const auto &face : polyhedronFaces_) {
        QPolygonF polygon;
        qreal depth = 0;
        for (const auto &corner : face) {
            const auto rotated = rotation.rotatedVector(corner);
            polygon << project(rotated);
            depth += rotated.z();
        }
        drawOrder.push_back({depth / face.size(), projectedFaces.size(), DrawKind::Face});
        projectedFaces.push_back(polygon);
    }
    const auto addLine = [&](const ProjectedAtom &start, const ProjectedAtom &finish,
                             qreal startRadius, qreal finishRadius, Stroke stroke) {
        const QPointF delta = finish.position - start.position;
        const qreal length = std::hypot(delta.x(), delta.y());
        if (length <= startRadius + finishRadius) {
            return;
        }
        if (stroke == Stroke::Guide) {
            for (qreal pixel = startRadius; pixel < length - finishRadius; pixel += 10) {
                const auto begin = pixel / length;
                const auto end = std::min(pixel + 6, length - finishRadius) / length;
                drawOrder.push_back({start.depth + (finish.depth - start.depth) * (begin + end) / 2,
                                     segments.size(), DrawKind::Connection});
                segments.push_back({QLineF(start.position + delta * begin, start.position + delta * end), stroke});
            }
            return;
        }
        const int segmentCount = std::clamp(static_cast<int>(std::ceil(length / 9)), 1, 96);
        const qreal first = startRadius / length;
        const qreal step = (1 - (startRadius + finishRadius) / length) / segmentCount;
        for (int segment = 0; segment < segmentCount; ++segment) {
            const qreal begin = first + segment * step;
            const qreal middle = begin + step * 0.5;
            drawOrder.push_back({start.depth + (finish.depth - start.depth) * middle,
                                 segments.size(), DrawKind::Connection});
            segments.push_back({QLineF(start.position + delta * begin,
                                       start.position + delta * (begin + step)), stroke});
        }
    };
    if (showCellFrame_ && model_) {
        std::array<ProjectedAtom, 8> corners;
        for (std::size_t corner = 0; corner < corners.size(); ++corner) {
            const auto point = rotation.rotatedVector(cellPosition(cellCorner(corner)));
            corners[corner] = {project(point), point.z(), 0};
        }
        std::vector<std::pair<double, double>> covered;
        for (const auto &edge : frameEdges_) {
            const auto &start = corners[edge.start];
            const auto &end = corners[edge.finish];
            const QLineF line(start.position, end.position);
            const double length = line.length();
            if (length < 1e-5) {
                continue;
            }
            covered.clear();
            if (showConnections_ || !neighborhood_.empty()) {
                covered = edge.bondIntervals;
            }
            for (const auto &[atom, t] : edge.incidentAtoms) {
                if (atomVisible(atom)) {
                    const double extent = atoms[atom].radius / length;
                    covered.emplace_back(std::max(0., t - extent), std::min(1., t + extent));
                }
            }
            const auto pointAt = [&](double t) -> ProjectedAtom {
                return {line.pointAt(t), start.depth + (end.depth - start.depth) * t, 0};
            };
            std::sort(covered.begin(), covered.end());
            double cursor = 0;
            for (const auto &[first, last] : covered) {
                if (first > cursor) {
                    addLine(pointAt(cursor), pointAt(first), 0, 0, Stroke::Frame);
                }
                cursor = std::max(cursor, last);
            }
            if (cursor < 1) {
                addLine(pointAt(cursor), end, 0, 0, Stroke::Frame);
            }
        }
    }
    std::array<bool, 2> overlaps{};
    if (showConnections_ || !neighborhood_.empty()) {
        for (const auto &connection : connections_) {
            auto stroke = connection.onRing ? Stroke::Ring : Stroke::Bond;
            for (std::size_t i = 1; i < measurementIndices_.size(); ++i) {
                const auto a = measurementIndices_[i - 1], b = measurementIndices_[i];
                if ((a == connection.source && b == connection.target) || (b == connection.source && a == connection.target)) {
                    stroke = Stroke::MeasuredBond;
                    overlaps[i - 1] = true;
                }
            }
            addLine(atoms[connection.source], atoms[connection.target],
                    atomVisible(connection.source) ? atoms[connection.source].radius : 0,
                    atomVisible(connection.target) ? atoms[connection.target].radius : 0,
                    stroke);
        }
    }
    for (std::size_t i = 1; i < measurementIndices_.size(); ++i) {
        if (!overlaps[i - 1]) {
            const auto a = measurementIndices_[i - 1], b = measurementIndices_[i];
            addLine(atoms[a], atoms[b], atomVisible(a) ? atoms[a].radius : 0,
                    atomVisible(b) ? atoms[b].radius : 0, Stroke::Guide);
        }
    }
    if (showAtoms_ || !neighborhood_.empty()) {
        for (std::size_t index = 0; index < atoms.size(); ++index) {
            if (atomVisible(index)) {
                drawOrder.push_back({atoms[index].depth, index, DrawKind::Atom});
            }
        }
    }
    std::stable_sort(drawOrder.begin(), drawOrder.end(), [](const DrawItem &left, const DrawItem &right) {
        return left.depth < right.depth;
    });

    const QPen facePen(QColor(13, 109, 136, 155), 1.0, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin);
    const QBrush faceBrush(QColor(44, 158, 187, 48));
    const std::array<QPen, 5> linePens{
        QPen(QColor("#343a41"), 1.1, Qt::SolidLine, Qt::RoundCap),
        QPen(QColor("#5b7f9d"), 5.5, Qt::SolidLine, Qt::RoundCap),
        QPen(QColor("#ce8b18"), 6.5, Qt::SolidLine, Qt::RoundCap),
        QPen(QColor("#5b7f9d"), 5.5, Qt::SolidLine, Qt::RoundCap),
        QPen(QColor("#ce8b18"), 2.2, Qt::SolidLine, Qt::FlatCap)};
    for (const auto &item : drawOrder) {
        if (item.kind == DrawKind::Face) {
            painter.setPen(facePen);
            painter.setBrush(faceBrush);
            painter.drawPolygon(projectedFaces[item.index]);
            continue;
        }
        if (item.kind == DrawKind::Connection) {
            const auto &segment = segments[item.index];
            if (segment.stroke == Stroke::MeasuredBond) {
                const auto normal = segment.line.normalVector().unitVector();
                const QPointF offset = (normal.p2() - normal.p1()) * 3.2;
                painter.setPen(QPen(QColor("#df9a1d"), 1.9, Qt::SolidLine, Qt::RoundCap));
                painter.drawLine(segment.line.translated(offset));
                painter.drawLine(segment.line.translated(-offset));
            }
            painter.setPen(linePens[static_cast<std::size_t>(segment.stroke)]);
            painter.drawLine(segment.line);
            continue;
        }
        const auto &atom = atoms[item.index];
        const auto &image = images_[item.index];
        const auto &element = model_->sites()[image.site];
        const QColor color = elementColor(element.atomicNumber);
        QRadialGradient sphere(atom.position - QPointF(atom.radius * 0.32, atom.radius * 0.35),
                               atom.radius * 1.4);
        sphere.setColorAt(0, color.lighter(155));
        sphere.setColorAt(0.5, color);
        sphere.setColorAt(1, color.darker(205));
        painter.setPen(QPen(color.lighter(112), 0.8));
        painter.setBrush(sphere);
        painter.drawEllipse(atom.position, atom.radius, atom.radius);
        const bool selected = (selected_ && *selected_ == image)
            || std::find(measurementIndices_.begin(), measurementIndices_.end(), item.index) != measurementIndices_.end();
        const bool onRing = std::find(highlightedRing_.begin(), highlightedRing_.end(), image)
            != highlightedRing_.end();
        if (selected || onRing) {
            const qreal radius = atom.radius + (selected ? 3 : 0);
            painter.setBrush(Qt::NoBrush);
            painter.setPen(QPen(QColor("#aa660a"), selected ? 4.0 : 2.8));
            painter.drawEllipse(atom.position, radius, radius);
            painter.setPen(QPen(QColor("#ffc54e"), selected ? 2.0 : 1.2));
            painter.drawEllipse(atom.position, radius, radius);
        }
        if (showLabels_) {
            painter.setPen(QColor("#112238"));
            painter.drawText(QRectF(atom.position - QPointF(13, 10), QSizeF(26, 20)),
                             Qt::AlignCenter, QString::fromStdString(element.symbol));
        }
    }

    const QPointF origin(42, height() - 39);
    if (!model_) {
        return;
    }
    const std::array<QVector3D, 3> axes{{cellPosition({1, 0, 0}).normalized(),
                                         cellPosition({0, 1, 0}).normalized(),
                                         cellPosition({0, 0, 1}).normalized()}};
    const std::array<QColor, 3> colors{{QColor("#a4443c"), QColor("#237552"), QColor("#285eaa")}};
    const QString axisLabels = QStringLiteral("abc");
    for (std::size_t axis = 0; axis < axes.size(); ++axis) {
        const auto projected = rotation.rotatedVector(axes[axis]);
        const QPointF offset(projected.x(), -projected.y());
        painter.setPen(QPen(colors[axis], 1.5));
        painter.drawLine(origin, origin + offset * 23);
        const QPointF label = origin + offset * 32;
        painter.drawText(QRectF(label - QPointF(6, 8), QSizeF(12, 16)),
                         Qt::AlignCenter, axisLabels.at(axis));
    }
}

void CrystalView::mousePressEvent(QMouseEvent *event)
{
    if (event->button() != Qt::LeftButton) {
        return;
    }
    pressPoint_ = lastPoint_ = event->position();
    dragging_ = false;
    draggingAtom_ = false;
    if (creationMode_) {
        if (const auto picked = atomAt(event->position())) {
            pickAtom(*picked);
            draggingAtom_ = true;
        }
    }
    setCursor(Qt::ClosedHandCursor);
}

void CrystalView::mouseMoveEvent(QMouseEvent *event)
{
    if (!(event->buttons() & Qt::LeftButton)) {
        return;
    }
    if (!dragging_ && (event->position() - pressPoint_).manhattanLength() < 4) {
        return;
    }
    dragging_ = true;
    const QPointF delta = event->position() - lastPoint_;
    if (creationMode_ && draggingAtom_ && selected_) {
        dragSelectedAtom(delta);
        lastPoint_ = event->position();
        return;
    }
    const float pixels = static_cast<float>(std::hypot(delta.x(), delta.y()));
    if (pixels == 0.0f) {
        return;
    }
    const QVector3D screenAxis(static_cast<float>(delta.y()), static_cast<float>(delta.x()), 0);
    const auto increment = QQuaternion::fromAxisAndAngle(screenAxis, pixels * rotationSensitivity_);
    orientation_ = (increment * orientation_).normalized();
    lastPoint_ = event->position();
    update();
}

void CrystalView::refreshEditedOrbit(CellOffset wrap)
{
    for (int i = 0; i < 3; ++i) selected_->cell[i] += wrap[i];
    const auto scale = fitScale_;
    setHighlightedRing({});
    if (draggingAtom_) fitScale_ = scale;
}

void CrystalView::dragSelectedAtom(QPointF pixels)
{
    // Project the allowed basis onto the screen and solve its two-row
    // least-squares system. Edge-on directions are handled by the sliders.
    const auto basis = model_->freeCoordinates(selected_->site);
    std::array<QPointF, 3> columns{};
    double xx = 0, xy = 0, yy = 0;
    for (const auto &parameter : basis) {
        const auto v = orientation_.rotatedVector(cellPosition(parameter.direction));
        const QPointF p(v.x(), -v.y());
        columns[parameter.axis] = p;
        xx += p.x()*p.x();
        xy += p.x()*p.y();
        yy += p.y()*p.y();
    }
    const double angle = .5 * std::atan2(2*xy, xx-yy);
    const QPointF major(std::cos(angle), std::sin(angle));
    QPointF solution;
    for (const auto &axis : {major, QPointF(-major.y(), major.x())}) {
        const double weight = xx*axis.x()*axis.x() + 2*xy*axis.x()*axis.y() + yy*axis.y()*axis.y();
        if (weight > std::max(1e-12, (xx+yy)*1e-6)) {
            solution += axis * (QPointF::dotProduct(pixels, axis) / (weight * viewScale()));
        }
    }
    Coordinates change{};
    for (int i = 0; i < 3; ++i) change[i] = QPointF::dotProduct(columns[i], solution);
    if (change != Coordinates{}) emit atomDragged(change);
}

void CrystalView::mouseReleaseEvent(QMouseEvent *event)
{
    if (event->button() != Qt::LeftButton) {
        return;
    }
    setCursor(Qt::OpenHandCursor);
    draggingAtom_ = false;
    if (!dragging_) {
        if (const auto picked = atomAt(event->position())) {
            pickAtom(*picked);
        }
    }
}

void CrystalView::mouseDoubleClickEvent(QMouseEvent *event)
{
    mousePressEvent(event);
    if (event->button() == Qt::LeftButton && !atomAt(event->position())) {
        dragging_ = true;
        beginMeasurement(Measurement::None);
    }
}

std::optional<AtomImage> CrystalView::atomAt(const QPointF &position) const
{
    if (!showAtoms_ && neighborhood_.empty()) {
        return std::nullopt;
    }

    const auto atoms = projectedAtoms(orientation_);
    std::size_t picked = atoms.size();
    for (std::size_t index = 0; index < atoms.size(); ++index) {
        if (!atomVisible(index)) {
            continue;
        }
        const QPointF delta = atoms[index].position - position;
        if (QPointF::dotProduct(delta, delta) <= atoms[index].radius * atoms[index].radius
            && (picked == atoms.size() || atoms[index].depth >= atoms[picked].depth)) {
            picked = index;
        }
    }
    return picked != atoms.size() ? std::optional{images_[picked]} : std::nullopt;
}

void CrystalView::wheelEvent(QWheelEvent *event)
{
    zoom_ = std::clamp(zoom_ * std::pow(1.13, event->angleDelta().y() / 120.0), 0.55, 2.7);
    update();
    event->accept();
}
