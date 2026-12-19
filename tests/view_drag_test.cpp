#include "crystalview.h"

#include <QApplication>
#include <QMouseEvent>
#include <QPixmap>

#include <cmath>
#include <iostream>

namespace {

void gesture(CrystalView &view, QPointF start, QPointF delta)
{
    QMouseEvent press(QEvent::MouseButtonPress, start, start, Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
    QApplication::sendEvent(&view, &press);
    const auto end = start + delta;
    QMouseEvent move(QEvent::MouseMove, end, end, Qt::NoButton, Qt::LeftButton, Qt::NoModifier);
    QApplication::sendEvent(&view, &move);
    QMouseEvent release(QEvent::MouseButtonRelease, end, end, Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
    QApplication::sendEvent(&view, &release);
}

bool checkDrag(int pitch, crystal::Coordinates fractional, QPointF delta)
{
    const crystal::CrystalModel model(crystal::UnitCell({10, 10, 10}, {90, 90, 90}), {{6, fractional, "C", "C1"}});
    CrystalView view;
    view.resize(600, 600);
    view.setModel(model);
    view.setRotationSensitivity(1);
    view.resetCamera();
    const QPointF center(300, 294);
    gesture(view, center, {0, -24});
    gesture(view, center, {32, 0});
    if (pitch != 0) {
        gesture(view, center, {0, static_cast<double>(pitch)});
    }
    gesture(view, center, delta);
    if (view.selectedAtom()) {
        return false;
    }

    const double degrees = std::hypot(delta.x(), delta.y());
    const double distance = 600 * 0.54 * 0.25 * std::sin(degrees * std::acos(-1.0) / 180);
    gesture(view, center + delta * (distance / degrees), {});
    return view.selectedAtom().has_value() && view.selectedAtom()->site == 0;
}

bool checkCrystalDirection(std::size_t axis, bool reciprocal)
{
    // For equal 60-degree angles, a* has fractional direction (3,-1,-1)
    // and the other reciprocal axes are its cyclic permutations.
    crystal::Coordinates near{}, far{};
    for (std::size_t i = 0; i < 3; ++i) {
        const double offset = i == axis ? .30 : (reciprocal ? -.10 : 0.);
        near[i] = .5 + offset;
        far[i] = .5 - offset;
    }
    const crystal::CrystalModel model(crystal::UnitCell({10, 10, 10}, {60, 60, 60}),
                                      {{6, far, "C", "back"}, {8, near, "O", "front"}});
    CrystalView view;
    view.resize(600, 600);
    view.setModel(model);
    view.viewAlongAxis(axis, reciprocal);
    gesture(view, {300, 294}, {});
    return view.selectedAtom() && view.selectedAtom()->site == 1;
}

bool checkRockSaltFrame()
{
    crystal::CrystalModel model(crystal::Structure::RockSalt);
    CrystalView view;
    view.resize(600, 600);
    view.setModel(model);
    const auto frameChangesImage = [&] {
        view.setShowCellFrame(false);
        const auto without = view.grab().toImage();
        view.setShowCellFrame(true);
        return without != view.grab().toImage();
    };
    for (int step = 0; step < 12; ++step) {
        if (frameChangesImage()) {
            return false;
        }
        gesture(view, {300, 294}, {51, -29});
    }
    view.viewAlongAxis(0, false);
    if (frameChangesImage()) {
        return false;
    }
    view.setShowAtoms(false);
    if (frameChangesImage()) {
        return false;
    }
    model.setBondTypeEnabled(0, false);
    view.refreshConnections();
    return frameChangesImage();
}

// Eight neighbors at the corners of a cube. Each face has four coplanar corners.
bool checkCubicPolyhedron()
{
    const crystal::CrystalModel model(crystal::UnitCell({4.123, 4.123, 4.123}, {90, 90, 90}),
                                      {{55, {.5, .5, .5}, "Cs", "Cs1"}, {17, {}, "Cl", "Cl1"}});
    CrystalView view;
    view.resize(600, 600);
    view.setModel(model);
    view.selectSite(0);
    const auto without = view.grab().toImage();
    view.setShowPolyhedra(true);
    return model.neighbors(0).size() == 8 && without != view.grab().toImage();
}

}

int main(int argc, char **argv)
{
    QApplication app(argc, argv);
    if (!checkRockSaltFrame()) {
        std::cerr << "Unexpected cell-frame visibility along rock-salt bonds\n";
        return 1;
    }
    if (!checkCubicPolyhedron()) {
        std::cerr << "Missing coordination polyhedron with coplanar corners\n";
        return 1;
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
        if (!checkCrystalDirection(axis, false) || !checkCrystalDirection(axis, true)) {
            std::cerr << "Incorrect viewing direction for lattice axis " << axis << '\n';
            return 1;
        }
    }
    for (const QPointF delta : {QPointF{30, 0}, QPointF{0, 30}, QPointF{-30, 0}, QPointF{18, -24}}) {
        if (!checkDrag(0, {.5, .5, .75}, delta) || !checkDrag(90, {.5, .75, .5}, delta)
            || !checkDrag(180, {.5, .5, .25}, delta)) {
            std::cerr << "Front atom did not follow the screen drag " << delta.x() << ", " << delta.y() << '\n';
            return 1;
        }
    }
}
