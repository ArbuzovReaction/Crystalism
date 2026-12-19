#pragma once

#include "cifimport.h"

#include <QMainWindow>

#include <array>
#include <memory>
#include <optional>
#include <vector>

class CrystalView;
class QCheckBox;
class QComboBox;
class QLabel;
class QListWidget;
class QPlainTextEdit;
class QPushButton;
class QTableWidget;
class QStackedWidget;
class QSlider;
class QScrollArea;
class QDoubleSpinBox;

class MainWindow : public QMainWindow {
public:
    MainWindow();
    void importFile(const QString &path);

private:
    void openSettings();
    void importStructure();
    void activateStructure(int row);
    void updateEntryLabels(const QString &formula);
    void structureMenu(int row, const QPoint &position);
    bool eventFilter(QObject *object, QEvent *event) override;
    void refreshStructureView();
    void refreshTypeFilters();
    void refreshBondAnalysis();
    void refreshSelection();
    void refreshCreation(bool report);
    void populateOrbitEditors();
    void syncOrbitEditors(std::size_t group, int inputAxis = -1, double inputValue = 0);
    void editCoordinates(crystal::Coordinates change, int inputAxis = -1, double inputValue = 0);
    void refreshSiteDetails();
    void reportMeasurement(bool complete);
    void detectShortestRing();
    void showRing(int index);
    void detectPeriodicComponents();
    void showNeighborhood(int depth);
    void inspectSpaceGroup();
    enum class CifVersion { Edited, RevisedSymmetry };
    void saveCif(CifVersion version);

    struct Entry : crystal::CifImport {
        QString path;
        QString formula;
        std::vector<bool> visibleAtoms;
        std::optional<crystal::SpaceGroupCheck> symmetryCheck;
    };
    std::vector<std::unique_ptr<Entry>> imports_;
    Entry *active_ = nullptr;
    QWidget *structureControls_ = nullptr;
    QPushButton *settings_ = nullptr;
    QStackedWidget *viewerPages_ = nullptr;
    bool creationPageActive_ = false;
    QPushButton *creationMode_ = nullptr;
    QLabel *orbitLabel_ = nullptr;
    QScrollArea *orbitScroll_ = nullptr;
    struct CoordinateEditor {
        std::size_t axis;
        QSlider *slider;
        QDoubleSpinBox *input;
        double value;
    };
    std::vector<std::vector<CoordinateEditor>> orbitEditors_;
    CrystalView *view_ = nullptr;
    QComboBox *structures_ = nullptr;
    QTableWidget *siteTable_ = nullptr;
    QLabel *structureTitle_ = nullptr;
    QLabel *composition_ = nullptr;
    QLabel *legend_ = nullptr;
    QLabel *siteDetails_ = nullptr;
    QPushButton *findRing_ = nullptr;
    QPushButton *exploreNeighbors_ = nullptr;
    QWidget *layerControls_ = nullptr;
    QLabel *layerStatus_ = nullptr;
    QPushButton *lessDepth_ = nullptr;
    QPushButton *moreDepth_ = nullptr;
    crystal::Neighborhood neighborhood_;
    int depth_ = 0;
    QPushButton *saveSymmetry_ = nullptr;
    QWidget *ringNavigation_ = nullptr;
    QComboBox *ringFamilySelector_ = nullptr;
    QPushButton *previousRing_ = nullptr;
    QPushButton *nextRing_ = nullptr;
    QLabel *ringPosition_ = nullptr;
    std::vector<crystal::RingFamily> ringFamilies_;
    int ringIndex_ = 0;
    QListWidget *atomTypes_ = nullptr;
    QCheckBox *showBonds_ = nullptr;
    QListWidget *bondTypes_ = nullptr;
    QPlainTextEdit *output_ = nullptr;
    std::array<QLabel *, 3> shellValues_{};
    double rotationSensitivity_ = 0.0;
    double candidateRatio_ = crystal::defaultBondRatio;
};
