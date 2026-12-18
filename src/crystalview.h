#pragma once

#include "crystalmodel.h"

#include <QPointF>
#include <QQuaternion>
#include <QVector3D>
#include <QWidget>

#include <array>
#include <optional>
#include <utility>
#include <vector>

class QColor;

QColor elementColor(int atomicNumber);

class CrystalView : public QWidget {
    Q_OBJECT

public:
    static constexpr double defaultRotationSensitivity = 0.25;

    explicit CrystalView(QWidget *parent = nullptr);

    void setModel(const crystal::CrystalModel &model);
    void clearModel();
    void selectSite(int site);
    enum class Measurement { None, Distance, Angle };
    void beginMeasurement(Measurement mode);
    bool isMeasuring() const { return measurement_ != Measurement::None; }
    const std::vector<crystal::AtomImage> &measurementAtoms() const { return measurementAtoms_; }
    const std::optional<crystal::AtomImage> &selectedAtom() const;
    void setHighlightedRing(std::vector<crystal::AtomImage> ring);
    std::size_t setNeighborhood(std::vector<crystal::AtomImage> atoms);
    void setShowAtoms(bool show);
    void setAtomTypeVisible(std::size_t type, bool visible);
    void refreshConnections();
    void setShowConnections(bool show);
    void setShowLabels(bool show);
    void setShowCellFrame(bool show);
    void setShowExternalNeighbors(bool show);
    void setShowPolyhedra(bool show);
    void setRotationSensitivity(double degreesPerPixel);
    void resetCamera();
    void setCreationMode(bool enabled) { creationMode_ = enabled; }
    void refreshEditedOrbit(crystal::CellOffset wrap);
    void viewAlongAxis(std::size_t axis, bool reciprocal);

signals:
    void selectionChanged();
    void measurementAtomPicked(bool complete);
    void atomDragged(crystal::Coordinates parameterChanges);

protected:
    void paintEvent(QPaintEvent *event) override;
    void mousePressEvent(QMouseEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void mouseReleaseEvent(QMouseEvent *event) override;
    void mouseDoubleClickEvent(QMouseEvent *event) override;
    void wheelEvent(QWheelEvent *event) override;

private:
    struct ProjectedAtom {
        QPointF position;
        qreal depth;
        qreal radius;
    };

    struct Connection {
        std::size_t source;
        std::size_t target;
        bool onRing = false;
    };

    struct FrameEdge {
        std::size_t start, finish;
        // Positions and intervals are fractions along this cell edge.
        std::vector<std::pair<std::size_t, double>> incidentAtoms;
        std::vector<std::pair<double, double>> bondIntervals;
    };

    void rebuildScene();
    void appendCellImages();
    void rebuildFrameEdges();
    std::size_t addImage(const crystal::AtomImage &image);
    void refreshPolyhedra();
    void addPolyhedron(const crystal::AtomImage &center, bool restrictToCell);
    void updateFitScale();
    void setSelection(std::optional<crystal::AtomImage> image);
    void pickAtom(crystal::AtomImage image);
    void dragSelectedAtom(QPointF pixels);
    std::optional<crystal::AtomImage> atomAt(const QPointF &position) const;
    bool atomVisible(std::size_t index) const;
    QVector3D positionOf(const crystal::AtomImage &image) const;
    QVector3D cellPosition(const crystal::Coordinates &centeredFractional) const;
    std::vector<ProjectedAtom> projectedAtoms(const QQuaternion &rotation) const;
    QPointF project(const QVector3D &point) const;
    qreal viewScale() const;

    const crystal::CrystalModel *model_ = nullptr;
    double cellScale_ = 1;
    std::vector<double> atomRadii_;
    std::vector<crystal::AtomImage> images_;
    std::size_t baseImageCount_ = 0;
    std::vector<QVector3D> positions_;
    std::vector<Connection> connections_;
    std::vector<FrameEdge> frameEdges_;
    std::vector<bool> atomTypeVisible_;
    std::vector<std::vector<QVector3D>> polyhedronFaces_; // Convex polygons, vertices in order.
    std::optional<crystal::AtomImage> selected_;
    std::vector<crystal::AtomImage> highlightedRing_;
    std::vector<crystal::AtomImage> neighborhood_;
    Measurement measurement_ = Measurement::None;
    std::vector<crystal::AtomImage> measurementAtoms_;
    std::vector<std::size_t> measurementIndices_;
    qreal fitScale_ = 0.54;
    QPointF pressPoint_;
    QPointF lastPoint_;
    bool dragging_ = false;
    bool creationMode_ = false;
    bool draggingAtom_ = false;
    bool showAtoms_ = true;
    bool showConnections_ = true;
    bool showLabels_ = false;
    bool showCellFrame_ = true;
    bool showExternalNeighbors_ = false;
    bool showPolyhedra_ = false;
    float rotationSensitivity_ = static_cast<float>(defaultRotationSensitivity);
    QQuaternion orientation_;
    qreal zoom_ = 1.0;
};
