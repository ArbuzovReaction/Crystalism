#include "mainwindow.h"
#include "crystalview.h"

#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QEnterEvent>
#include <QFileDialog>
#include <QFileInfo>
#include <QKeyEvent>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QMenu>
#include <QMessageBox>
#include <QMouseEvent>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QScrollArea>
#include <QScrollBar>
#include <QSettings>
#include <QSplitter>
#include <QSlider>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QToolButton>
#include <QTimer>

#include <cstdlib>
#include <iostream>

namespace {
void require(bool ok, const char *message)
{
    if (!ok) {
        std::cerr << message << std::endl;
        std::exit(1);
    }
}

void importFiles(QPushButton *button, const QStringList &files)
{
    QTimer::singleShot(0, [files] {
        auto *dialog = qobject_cast<QFileDialog *>(QApplication::activeModalWidget());
        require(dialog && dialog->fileMode() == QFileDialog::ExistingFiles, "Expected multi-file picker");
        QStringList names;
        for (const auto &path : files) {
            names << QStringLiteral("\"%1\"").arg(path);
        }
        dialog->findChild<QLineEdit *>("fileNameEdit")->setText(names.join(' '));
        QMetaObject::invokeMethod(dialog, "accept", Qt::DirectConnection);
    });
    button->click();
}

bool hasCheckMark(const QImage &indicator)
{
    QRect blue;
    for (int y = 0; y < indicator.height(); ++y) {
        for (int x = 0; x < indicator.width(); ++x) {
            if (indicator.pixelColor(x, y) == QColor("#235e85")) {
                blue |= QRect(x, y, 1, 1);
            }
        }
    }
    const QRect inner = blue.adjusted(3, 3, -3, -3);
    for (int y = inner.top(); y <= inner.bottom(); ++y) {
        for (int x = inner.left(); x <= inner.right(); ++x) {
            if (indicator.pixelColor(x, y) == QColor(Qt::white)) {
                return true;
            }
        }
    }
    return false;
}

void removeRow(QComboBox *combo, int row, bool confirm)
{
    combo->showPopup();
    auto *list = combo->view();
    const QPoint point = list->visualRect(list->model()->index(row, 0)).center();
    QTimer::singleShot(0, [confirm] {
        auto *menu = qobject_cast<QMenu *>(QApplication::activePopupWidget());
        require(menu && menu->actions().first()->text() == QStringLiteral("移除导入晶体"), "Missing remove action");
        menu->setActiveAction(menu->actions().first());
        QKeyEvent enter(QEvent::KeyPress, Qt::Key_Return, Qt::NoModifier);
        QApplication::sendEvent(menu, &enter);
        QTimer::singleShot(0, [confirm] {
            auto *box = qobject_cast<QMessageBox *>(QApplication::activeModalWidget());
            require(box, "Missing removal confirmation");
            box->button(confirm ? QMessageBox::Yes : QMessageBox::Cancel)->click();
        });
    });
    for (auto type : {QEvent::MouseButtonPress, QEvent::MouseButtonRelease}) {
        QMouseEvent event(type, point, list->viewport()->mapToGlobal(point), Qt::RightButton,
                          type == QEvent::MouseButtonPress ? Qt::RightButton : Qt::NoButton, Qt::NoModifier);
        QApplication::sendEvent(list->viewport(), &event);
    }
}
}

int main(int argc, char **argv)
{
    QApplication::setAttribute(Qt::AA_DontUseNativeDialogs);
    QApplication app(argc, argv);
    QTemporaryDir directory;
    QSettings::setDefaultFormat(QSettings::IniFormat);
    QSettings::setPath(QSettings::IniFormat, QSettings::UserScope, directory.path());
    app.setOrganizationName("CrystalithmTest");
    app.setApplicationName("Crystalithm");
    MainWindow window;
    window.show();
    app.processEvents();
    auto *combo = window.findChild<QComboBox *>("structures");
    auto *wordmark = window.findChild<QLabel *>("wordmark");
    require(wordmark && wordmark->text() == "Crystalithm"
            && window.windowTitle().startsWith("Crystalithm "), "Incorrect application name");
    auto *atoms = window.findChild<QListWidget *>("atomTypes");
    auto *bonds = window.findChild<QListWidget *>("bondTypes");
    auto *table = window.findChild<QTableWidget *>();
    QPushButton *open = nullptr;
    for (auto *button : window.findChildren<QPushButton *>()) {
        if (button->text() == QStringLiteral("导入 CIF…")) {
            open = button;
        }
    }
    require(open && open->isEnabled() && !combo->isEnabled() && wordmark->isVisible()
            && !atoms->isEnabled() && combo->count() == 0, "Incorrect initial empty state");

    // Optional file arguments exercise the same multi-select dialog on local CIFs.
    if (argc > 1) {
        const auto paths = app.arguments().mid(1);
        importFiles(open, paths);
        require(combo->count() == paths.size(), "Files missing after import");
        for (int i = 0; i < combo->count(); ++i) {
            combo->setCurrentIndex(i);
            std::cout << combo->currentText().toStdString() << " " << table->rowCount() << " sites\n";
        }
        return 0;
    }
    const auto writeCif = [&](QString name, QByteArray sites, QByteArray length = "10", QByteArray group = "1") {
        QFile file(directory.filePath(name));
        require(file.open(QIODevice::WriteOnly), "Could not write CIF fixture");
        file.write("data_test\n_space_group_IT_number " + group + "\n_cell_length_a " + length +
                   "\n_cell_length_b " + length + "\n_cell_length_c " + length + "\n"
                   "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                   "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n"
                   "_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n");
        file.write(sites);
        return file.fileName();
    };
    const auto first = writeCif("one.cif", "C1 C .1 .1 .1 1\nC2 C .24 .1 .1 1\n");
    const auto second = writeCif("two.cif", "O1 O .1 .1 .1 .5\nNa1 Na .3 .1 .1 1\n");
    importFiles(open, {first, second});
    require(combo->count() == 2 && combo->itemText(0) == "C" && combo->currentText() == "Na2O"
            && !wordmark->isVisible(), "Wrong formulas or selection after batch import");
    combo->setCurrentIndex(0);
    for (auto *box : window.findChildren<QCheckBox *>()) {
        if (box->text() != QStringLiteral("显示原子")) {
            continue;
        }
        const QRect caption = box->rect().adjusted(25, 0, 0, 0);
        const auto checked = box->grab(caption).toImage();
        require(hasCheckMark(box->grab(QRect(0, 0, 24, box->height())).toImage()), "Missing master check mark");
        box->setChecked(false);
        require(box->grab(caption).toImage() == checked, "Checkbox caption moved on toggle");
        box->setChecked(true);
    }
    for (auto *list : {atoms, bonds}) {
        auto *expand = window.findChild<QToolButton *>(list->objectName() + "Expand");
        expand->click();
        app.processEvents();
        const auto rect = list->visualItemRect(list->item(0));
        require(hasCheckMark(list->viewport()->grab(QRect(rect.topLeft(), QSize(24, rect.height()))).toImage()),
                "Missing type filter check mark");
        const QPoint point(list->viewport()->width() - 2, rect.center().y());
        require(rect.contains(point), "Filter row does not span the viewport");
        for (auto type : {QEvent::MouseButtonPress, QEvent::MouseButtonRelease}) {
            QMouseEvent event(type, point, list->viewport()->mapToGlobal(point), Qt::LeftButton,
                              type == QEvent::MouseButtonPress ? Qt::LeftButton : Qt::NoButton, Qt::NoModifier);
            QApplication::sendEvent(list->viewport(), &event);
        }
        require(list->item(0)->checkState() == Qt::Unchecked, "Right side of filter row did not toggle");
        expand->click();
    }
    combo->setCurrentIndex(1);
    require(atoms->item(0)->checkState() == Qt::Checked && bonds->item(0)->checkState() == Qt::Checked,
            "Filters leaked across structures");
    combo->setCurrentIndex(0);
    require(atoms->item(0)->checkState() == Qt::Unchecked && bonds->item(0)->checkState() == Qt::Unchecked,
            "Structure filters lost on switch");
    removeRow(combo, 1, false);
    require(combo->count() == 2 && combo->currentText() == "C", "Cancel changed the list");
    removeRow(combo, 1, true);
    require(combo->count() == 1 && combo->currentText() == "C", "Removed the wrong crystal");
    importFiles(open, {second});
    require(combo->count() == 2 && combo->currentText() == "Na2O", "Second import replaced previous files");
    removeRow(combo, 1, true);
    require(combo->currentText() == "C" && atoms->item(0)->checkState() == Qt::Unchecked,
            "Active removal did not restore adjacent crystal");
    removeRow(combo, 0, true);
    require(wordmark->isVisible() && !combo->isEnabled() && !atoms->isEnabled()
            && open->isEnabled() && table->rowCount() == 0, "Incorrect final empty state");
    importFiles(open, {first});
    require(combo->currentText() == "C" && table->rowCount() == 2, "Cannot import after clearing list");
    const auto otherCarbon = writeCif("three.cif", "C1 C .5 .5 .5 1\n");
    importFiles(open, {otherCarbon});
    require(combo->itemText(0).contains("one.cif") && combo->currentText().contains("three.cif"),
            "Same-formula entries lack filenames");
    removeRow(combo, 0, true);
    require(combo->currentText() == "C" && table->rowCount() == 1, "Removal before active row changed model");

    const auto cubic = writeCif("cubic.cif", "C1 C 0 0 0 1\n", "1.5", "221");
    importFiles(open, {cubic});
    const auto buttonNamed = [&](const QString &text) -> QPushButton * {
        for (auto *button : window.findChildren<QPushButton *>()) {
            if (button->text() == text) {
                return button;
            }
        }
        return nullptr;
    };
    buttonNamed(QStringLiteral("算法"))->click();
    auto *find = window.findChild<QPushButton *>("findRing");
    auto *previous = buttonNamed(QStringLiteral("上一个环"));
    auto *next = buttonNamed(QStringLiteral("下一个环"));
    auto *view = window.findChild<CrystalView *>();
    auto *output = window.findChild<QPlainTextEdit *>("output");
    auto *split = window.findChild<QSplitter *>("inspectorSplit");
    require(split && split->orientation() == Qt::Vertical && split->count() == 2
            && split->widget(1)->isAncestorOf(output), "Terminal has no vertical splitter");
    const int initialHeight = output->height();
    split->setSizes({380, 160});
    app.processEvents();
    require(output->height() < initialHeight, "Terminal did not resize with the splitter");
    split->setSizes({240, 300});
    require(!find->isEnabled() && !next->isVisible(), "Stale ring controls before selection");
    view->selectSite(0);
    find->click();
    require(next->isVisible() && previous->isEnabled() && output->toPlainText().contains(QStringLiteral("共 12 个")),
            "Missing cubic ring orbit");
    const auto firstRing = view->grab().toImage();
    previous->click();
    require(view->grab().toImage() != firstRing, "Previous ring did not change highlight");
    next->click();
    require(view->grab().toImage() == firstRing, "Next ring did not wrap to initial highlight");
    bonds->item(0)->setCheckState(Qt::Unchecked);
    require(!previous->isVisible(), "Bond change left stale ring buttons");
    find->click();
    require(!next->isVisible() && output->toPlainText().contains(QStringLiteral("未找到环")), "Invalid empty orbit");
    bonds->item(0)->setCheckState(Qt::Checked);
    find->click();
    combo->setCurrentIndex(0);
    require(!next->isVisible() && !find->isEnabled(), "Structure change kept old rings");
    // Same cubic metric, but only the declared tetragonal operations relate rings.
    const auto tetragonal = writeCif("tetragonal.cif", "C1 C 0 0 0 1\n", "1.5", "123");
    importFiles(open, {tetragonal});
    view->selectSite(0);
    find->click();
    auto *families = window.findChild<QComboBox *>("ringFamilies");
    require(families->isVisible() && families->count() == 2, "Missing inequivalent ring families");
    const auto firstFamily = view->grab().toImage();
    QStringList entries;
    for (int row = 0; row < families->count(); ++row) {
        entries << families->itemText(row);
        require(output->toPlainText().contains(entries.last()), "Missing per-family terminal count");
    }
    require(entries.join(' ').contains(QStringLiteral("4 个环")) && entries.join(' ').contains(QStringLiteral("8 个环")),
            "Incorrect tetragonal orbit sizes");
    families->setCurrentIndex(1);
    const auto secondFamily = view->grab().toImage();
    require(firstFamily != secondFamily, "Selecting a family did not change the highlighted ring");
    const int count = entries[1].endsWith(QStringLiteral("4 个环")) ? 4 : 8;
    for (int i = 0; i < count; ++i) {
        next->click();
    }
    require(families->currentIndex() == 1 && view->grab().toImage() == secondFamily,
            "Navigation escaped the selected family");
    families->setCurrentIndex(0);
    require(view->grab().toImage() == firstFamily, "Family selection did not restart at the first ring");
    buttonNamed(QStringLiteral("显示"))->click();
    auto *inspect = buttonNamed(QStringLiteral("检查空间群"));
    auto *save = buttonNamed(QStringLiteral("保存"));
    for (auto *task : {inspect, buttonNamed(QStringLiteral("原子间距")), buttonNamed(QStringLiteral("夹角"))}) {
        window.findChild<QScrollArea *>()->ensureWidgetVisible(task);
        app.processEvents();
        const QRect geometry = task->geometry();
        const QPoint center = task->rect().center();
        QCursor::setPos(task->mapToGlobal(center));
        app.processEvents();
        QEnterEvent enter(center, task->mapTo(&window, center), task->mapToGlobal(center));
        task->setAttribute(Qt::WA_UnderMouse, true);
        QApplication::sendEvent(task, &enter);
        const auto hover = task->grab().toImage();
        bool darkBorder = false;
        for (int y = 0; y < std::min(6, hover.height()); ++y) {
            darkBorder |= hover.pixelColor(hover.width() / 2, y) == QColor("#173552");
        }
        if (!darkBorder || task->geometry() != geometry) {
            std::cerr << task->text().toStdString() << " hover=" << task->underMouse()
                      << " geometry=" << (task->geometry() == geometry) << " pixels:";
            for (int y = 0; y < 6; ++y) {
                std::cerr << ' ' << hover.pixelColor(hover.width()/2, y).name().toStdString();
            }
            std::cerr << std::endl;
        }
        require(darkBorder && task->geometry() == geometry,
                "Display task hover did not render the dark blue border in place");
        task->setAttribute(Qt::WA_UnderMouse, false);
        QEvent leave(QEvent::Leave);
        QApplication::sendEvent(task, &leave);
    }
    require(inspect->isVisible() && !save->isVisible(), "Unexpected symmetry controls before check");
    inspect->setFocus();
    inspect->click();
    require(!inspect->hasFocus(), "Space group task retained focus after completion");
    require(save->isVisible() && output->toPlainText().contains(QStringLiteral("国际编号 221")),
            "Missing cubic symmetry revision");
    const int revisedRow = combo->currentIndex();
    combo->setCurrentIndex(revisedRow - 1);
    inspect->click();
    require(!save->isVisible(), "Save offered for correct symmetry");
    combo->setCurrentIndex(revisedRow);
    require(save->isVisible(), "Revision lost after switching crystals");
    const QString revisedPath = directory.filePath("checked.cif");
    QTimer::singleShot(0, [revisedPath] {
        auto *dialog = qobject_cast<QFileDialog *>(QApplication::activeModalWidget());
        require(dialog && dialog->acceptMode() == QFileDialog::AcceptSave, "Missing CIF save dialog");
        dialog->selectFile(revisedPath);
        QMetaObject::invokeMethod(dialog, "accept", Qt::DirectConnection);
    });
    save->click();
    require(QFileInfo::exists(revisedPath), "Revised CIF missing at chosen path");
    importFiles(open, {revisedPath});
    inspect->click();
    require(!save->isVisible() && table->rowCount() == 1, "Saved CIF did not round-trip");

    const auto geometry = writeCif("geometry.cif", "C1 C .5 .5 .5 1\nC2 C .64 .5 .5 1\n"
                                  "O1 O .64 .78 .5 1\nHe1 He 0 .5 .5 1\n");
    importFiles(open, {geometry});
    view->viewAlongAxis(2, false);
    const auto clickView = [&](double x, double y, bool doubleClick = false) {
        const double scale = std::min(view->width(), view->height()) * .54;
        const QPointF point(view->width() * .5 + (x - .5) * scale, view->height() * .49 - (y - .5) * scale);
        QMouseEvent press(doubleClick ? QEvent::MouseButtonDblClick : QEvent::MouseButtonPress,
                          point, point, Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
        QApplication::sendEvent(view, &press);
        QMouseEvent release(QEvent::MouseButtonRelease, point, point, Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
        QApplication::sendEvent(view, &release);
    };
    auto *distance = buttonNamed(QStringLiteral("原子间距"));
    auto *angle = buttonNamed(QStringLiteral("夹角"));
    clickView(.5, .5);
    distance->setFocus();
    distance->click();
    require(!view->selectedAtom(), "Starting measurement retained previous selection");
    clickView(0, .5);
    clickView(1, .5);
    require(!distance->hasFocus(), "Distance task retained focus after completion");
    require(view->measurementAtoms().size() == 2 && output->toPlainText().endsWith("10.0000 Å")
            && output->toPlainText().contains(QStringLiteral("环境 4，分数坐标 (1, 0.5, 0.5)")),
            "Distance between two periodic images of one site is incorrect");
    clickView(.5, .5);
    require(view->measurementAtoms().empty() && view->selectedAtom().has_value(), "Normal click retained measurement");
    angle->setFocus();
    angle->click();
    clickView(.5, .5);
    clickView(.5, .5);
    require(view->measurementAtoms().size() == 1, "Duplicate pick advanced angle");
    clickView(.64, .5);
    clickView(.64, .78);
    require(!angle->hasFocus(), "Angle task retained focus after completion");
    require(view->measurementAtoms().size() == 3 && output->toPlainText().endsWith(QStringLiteral("90.00°")),
            "Angle did not use the second pick as vertex");
    clickView(.1, .1, true);
    require(view->measurementAtoms().empty() && !view->selectedAtom(), "Completed measurement persisted after clear");
    distance->click();
    clickView(.5, .5);
    clickView(.1, .1, true);
    clickView(.64, .5);
    require(view->measurementAtoms().empty() && view->selectedAtom().has_value(), "Partial measurement did not cancel");

    buttonNamed(QStringLiteral("创造"))->click();
    require(output->toPlainText().contains(QStringLiteral("3 个坐标自由度"))
            && output->toPlainText().endsWith("z 沿 [0, 0, 1]"), "Missing creation directions");
    auto *create = buttonNamed(QStringLiteral("创造模式"));
    clickView(.1, .1, true);
    create->click();
    app.processEvents();
    auto *orbitList = window.findChild<QWidget *>("orbitList");
    require(!view->selectedAtom() && orbitList && orbitList->findChildren<QSlider *>().size() == 12,
            "All four P1 groups should open with three free coordinates before selection");
    auto *orbitScroll = orbitList->parentWidget()->parentWidget();
    auto *scroll = qobject_cast<QScrollArea *>(orbitScroll);
    require(scroll && scroll->verticalScrollBar()->maximum() > 0, "Long orbit list is not scrollable");
    const QString fieldName = QStringLiteral("2. C2 · 1 位点 · x");
    QDoubleSpinBox *xInput = nullptr;
    QSlider *xSlider = nullptr;
    for (auto *input : window.findChildren<QDoubleSpinBox *>())
        if (input->accessibleName() == fieldName) xInput = input;
    for (auto *slider : window.findChildren<QSlider *>())
        if (slider->accessibleName() == fieldName) xSlider = slider;
    require(xInput && xInput->isVisible() && xSlider && xInput->value() == .64 && xSlider->width() > 80,
            "Missing usable free-coordinate slider for unselected site");
    scroll->ensureWidgetVisible(xSlider);
    xInput->setValue(.5);
    const QPointF handle = xSlider->rect().center();
    const QPointF shifted = handle + QPointF(xSlider->width() / 5, 0);
    QMouseEvent grab(QEvent::MouseButtonPress, handle, handle, Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
    QMouseEvent slide(QEvent::MouseMove, shifted, shifted, Qt::NoButton, Qt::LeftButton, Qt::NoModifier);
    QMouseEvent drop(QEvent::MouseButtonRelease, shifted, shifted, Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
    for (auto *event : {&grab, &slide, &drop}) QApplication::sendEvent(xSlider, event);
    require(xInput->value() > .65 && view->selectedAtom() && view->selectedAtom()->site == 1
            && xInput->value() == table->item(1, 1)->text().toDouble()
            && table->item(0, 1)->text().toDouble() == .5, "Dragging slider did not edit its own orbit");
    xInput->setValue(.68);
    require(xSlider->value() == 6800 && table->item(1, 1)->text().toDouble() == .68, "Numeric edit lost");
    xSlider->setValue(7000);
    require(xInput->value() == .7 && table->item(1, 1)->text().toDouble() == .7, "Slider edit lost");
    app.processEvents();
    const double scale = std::min(view->width(), view->height()) * .54;
    const QPointF from(view->width() * .5 + .2 * scale, view->height() * .49);
    const QPointF to = from + QPointF(.05 * scale, 0);
    QMouseEvent press(QEvent::MouseButtonPress, from, from, Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
    QMouseEvent move(QEvent::MouseMove, to, to, Qt::NoButton, Qt::LeftButton, Qt::NoModifier);
    QMouseEvent release(QEvent::MouseButtonRelease, to, to, Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
    for (auto *event : {&press, &move, &release}) QApplication::sendEvent(view, event);
    require(qAbs(xInput->value() - .75) < .001, "Atom did not follow pointer in creation mode");
    const double edited = table->item(1, 1)->text().toDouble();
    const int editedRow = combo->currentIndex();
    combo->setCurrentIndex(editedRow - 1);
    view->selectSite(0);
    require(output->toPlainText().endsWith(QStringLiteral("0 个坐标自由度。该位点固定。")),
            "Fixed site was reported as movable");
    combo->setCurrentIndex(editedRow);
    require(!create->isChecked() && table->item(1, 1)->text().toDouble() == edited,
            "Coordinate edit lost after switching imports");
    const auto inversion = writeCif("inversion.cif", "Na1 Na 0 0 0 1\nO1 O .2 .3 .4 1\n", "10", "2");
    importFiles(open, {inversion});
    create->click();
    orbitList = window.findChild<QWidget *>("orbitList");
    const auto sliders = orbitList->findChildren<QSlider *>();
    const auto toggles = orbitList->findChildren<QToolButton *>();
    require(sliders.size() == 3 && toggles.size() == 1 && !view->selectedAtom(),
            "Fixed site or symmetry mate has duplicate editors");
    auto *oxygenX = sliders.front();
    require(oxygenX->accessibleName() == QStringLiteral("2. O1 · 2 位点 · x"), "Wrong orbit representative");
    toggles.front()->click();
    require(!oxygenX->isVisible(), "Group collapse left controls visible");
    toggles.front()->click();
    oxygenX->setValue(2700);
    require(oxygenX->isVisible() && table->item(1, 1)->text().toDouble() == .27
            && table->item(2, 1)->text().toDouble() == .73 && table->item(0, 1)->text().toDouble() == 0,
            "Group slider did not move inversion partners together");
    auto *saveEdited = buttonNamed(QStringLiteral("另存为 CIF"));
    require(saveEdited && saveEdited->isVisible(), "Missing Save As CIF on creation page");
    const auto editedPath = directory.filePath(QStringLiteral("编辑副本.cif"));
    QTimer::singleShot(0, [editedPath] {
        auto *dialog = qobject_cast<QFileDialog *>(QApplication::activeModalWidget());
        require(dialog && QFileInfo(dialog->selectedFiles().value(0)).fileName() == "NaO2_ideal.cif",
                "Missing formula-based default CIF filename");
        dialog->selectFile(editedPath);
        QMetaObject::invokeMethod(dialog, "accept", Qt::DirectConnection);
    });
    saveEdited->click();
    require(QFileInfo::exists(editedPath), "Edited CIF missing at chosen path");
    importFiles(open, {editedPath});
    require(table->rowCount() == 3 && table->item(1, 1)->text().toDouble() == .27
            && table->item(2, 1)->text().toDouble() == .73,
            "Reopened CIF did not restore edited atomic positions");
    const auto sodium = writeCif("sodium.cif", "Na1 Na .1 .5 .5 1\nNa2 Na .4 .5 .5 1\nO1 O .25 .5 .5 1\n");
    importFiles(open, {sodium});
    buttonNamed(QStringLiteral("显示"))->click();
    require(bonds->count() == 3 && bonds->item(0)->text().contains(QStringLiteral("Na1–Na2"))
            && bonds->item(0)->checkState() == Qt::Unchecked && bonds->item(1)->checkState() == Qt::Checked,
            "Salt contact missing from bond list or initialized with wrong checkbox state");
    bonds->item(0)->setCheckState(Qt::Checked);
    const int sodiumRow = combo->currentIndex();
    combo->setCurrentIndex(sodiumRow - 1);
    combo->setCurrentIndex(sodiumRow);
    require(bonds->item(0)->checkState() == Qt::Checked, "User override of default lost on structure switch");
    buttonNamed(QStringLiteral("算法"))->click();
    buttonNamed(QStringLiteral("连通分量检测"))->click();
    require(output->toPlainText().contains(QStringLiteral("完整组成 Na2O")), "Component composition missing");
    auto *bfs = buttonNamed(QStringLiteral("近邻逐层展开（BFS）"));
    auto *less = buttonNamed(QStringLiteral("减少一层"));
    auto *more = buttonNamed(QStringLiteral("增加一层"));
    auto *status = window.findChild<QLabel *>("bfsLayerStatus");
    bfs->click();
    require(less->isVisible() && !less->isEnabled() && !more->isEnabled() && !view->selectedAtom(),
            "BFS must wait for a root");
    view->selectSite(0);
    require(status->text().contains(QStringLiteral("累计 3 个原子、3 条键"))
            && less->isEnabled() && !more->isEnabled(), "Lost the edge between two first-shell atoms");
    less->click();
    require(status->text().contains(QStringLiteral("累计 1 个原子、0 条键"))
            && !less->isEnabled() && more->isEnabled(), "Incorrect root-only view");
    more->click();
    importFiles(open, {cubic});
    require(!bfs->isChecked() && !more->isVisible(), "BFS persisted across imports");
    bfs->click();
    view->selectSite(0);
    for (int depth = 1; depth < 6; ++depth) {
        require(more->isEnabled(), "Premature end of cubic BFS");
        more->click();
    }
    require(!more->isEnabled() && status->text().contains(QStringLiteral("第 6 层")), "BFS exceeded depth limit");
    buttonNamed(QStringLiteral("显示"))->click();
    require(!bfs->isChecked(), "Leaving algorithm page did not restore the normal scene");
    const auto changeRatio = [&](double value) {
        QTimer::singleShot(0, [value] {
            auto *dialog = qobject_cast<QDialog *>(QApplication::activeModalWidget());
            auto *ratio = dialog->findChild<QDoubleSpinBox *>("candidateRatio");
            require(ratio, "Missing candidate ratio setting");
            ratio->setValue(value);
            dialog->accept();
        });
        buttonNamed(QStringLiteral("设置"))->click();
    };
    const auto pair = writeCif("bi.cif", "Bi1 Bi .1 .1 .1 1\nO1 O .358 .1 .1 1\n");
    importFiles(open, {pair});
    require(bonds->item(0)->checkState() == Qt::Unchecked && bonds->item(0)->toolTip().contains("1.2056"),
            "Missing Bi-O candidate ratio");
    bonds->item(0)->setCheckState(Qt::Checked);
    changeRatio(1.20);
    require(bonds->item(0)->flags() == Qt::NoItemFlags, "Settings left an obsolete candidate");
    changeRatio(1.25);
    require(bonds->item(0)->checkState() == Qt::Checked, "Settings lost explicit selection");
}
