#include "mainwindow.h"

#include "crystalview.h"
#include "cifimport.h"

#include <QButtonGroup>
#include <QCheckBox>
#include <QColor>
#include <QComboBox>
#include <QCoreApplication>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDir>
#include <QDoubleSpinBox>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QFrame>
#include <QGridLayout>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QMenu>
#include <QMessageBox>
#include <QMouseEvent>
#include <QPainter>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QScrollArea>
#include <QSaveFile>
#include <QSettings>
#include <QSignalBlocker>
#include <QSplitter>
#include <QSlider>
#include <QStackedWidget>
#include <QStyledItemDelegate>
#include <QStyleOptionButton>
#include <QTabWidget>
#include <QTableWidget>
#include <QToolButton>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <exception>
#include <map>
#include <stdexcept>
#include <utility>

using namespace crystal;

namespace {

void drawCheckMark(QPainter &painter, const QRect &box)
{
    painter.save();
    painter.translate(box.topLeft());
    painter.scale(box.width() / 17.0, box.height() / 17.0);
    painter.setRenderHint(QPainter::Antialiasing);
    painter.setPen(QPen(Qt::white, 1.9, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
    const QPointF points[] = {{3.8, 8.7}, {7.0, 11.8}, {13.2, 5.2}};
    painter.drawPolyline(points, 3);
    painter.restore();
}

class DisplayCheckBox : public QCheckBox {
public:
    using QCheckBox::QCheckBox;

protected:
    void paintEvent(QPaintEvent *event) override
    {
        QCheckBox::paintEvent(event);
        if (isChecked()) {
            QStyleOptionButton opt;
            initStyleOption(&opt);
            QPainter painter(this);
            drawCheckMark(painter, style()->subElementRect(QStyle::SE_CheckBoxIndicator, &opt, this));
        }
    }
};

class TypeFilterDelegate : public QStyledItemDelegate {
public:
    using QStyledItemDelegate::QStyledItemDelegate;

    void paint(QPainter *painter, const QStyleOptionViewItem &opt, const QModelIndex &index) const override
    {
        painter->save();
        const bool hovered = opt.state.testFlag(QStyle::State_MouseOver);
        const bool keyboardFocus = opt.state.testFlag(QStyle::State_HasFocus)
            && opt.state.testFlag(QStyle::State_KeyboardFocusChange);
        painter->fillRect(opt.rect, hovered || keyboardFocus ? QColor("#e6f2fb") :
                          opt.palette.color(index.row() % 2 ? QPalette::AlternateBase : QPalette::Base));
        QRect textRect = opt.rect.adjusted(3, 0, -2, 0);
        if (index.flags().testFlag(Qt::ItemIsUserCheckable)) {
            const bool checked = index.data(Qt::CheckStateRole).toInt() == Qt::Checked;
            QRect box(textRect.left(), 0, 17, 17);
            box.moveCenter(QPoint(box.center().x(), opt.rect.center().y()));
            painter->setRenderHint(QPainter::Antialiasing);
            painter->setPen(checked ? QColor("#235e85") : QColor("#8496a5"));
            painter->setBrush(checked ? QColor("#235e85") : QColor(Qt::white));
            painter->drawRoundedRect(QRectF(box).adjusted(.5, .5, -.5, -.5), 2, 2);
            if (checked) {
                drawCheckMark(*painter, box);
            }
            textRect.setLeft(box.right() + 7);
        }
        painter->setFont(opt.font);
        painter->setPen(opt.palette.color(QPalette::Text));
        const auto text = index.data(Qt::DisplayRole).toString();
        painter->drawText(textRect, Qt::AlignLeft | Qt::AlignVCenter,
                          opt.fontMetrics.elidedText(text, Qt::ElideRight, textRect.width()));
        painter->restore();
    }

    bool editorEvent(QEvent *event, QAbstractItemModel *model, const QStyleOptionViewItem &opt,
                     const QModelIndex &index) override
    {
        if (event->type() == QEvent::MouseButtonRelease && index.flags().testFlag(Qt::ItemIsUserCheckable)) {
            const auto *mouse = static_cast<QMouseEvent *>(event);
            if (mouse->button() == Qt::LeftButton && opt.rect.contains(mouse->position().toPoint())) {
                const bool checked = index.data(Qt::CheckStateRole).toInt() == Qt::Checked;
                return model->setData(index, checked ? Qt::Unchecked : Qt::Checked, Qt::CheckStateRole);
            }
        }
        return QStyledItemDelegate::editorEvent(event, model, opt, index);
    }
};

constexpr double minimumRotationSensitivity = 0.05;
constexpr double maximumRotationSensitivity = 1.0;
constexpr auto rotationSensitivityKey = "view/rotationSensitivity";
constexpr auto candidateRatioKey = "graph/candidateRatio";
constexpr double minCandidateRatio = 0.50;
constexpr double maxCandidateRatio = 2.00;
constexpr int maxRingSize = 12;
constexpr int maxBfsDepth = 6;
constexpr std::size_t maxBfsAtoms = 1000;
constexpr int coordinateSteps = 10000;

QLabel *label(const QString &text, const char *role = "")
{
    auto *result = new QLabel(text);
    result->setProperty("role", role);
    return result;
}

QLabel *paragraph(const QString &text)
{
    auto *result = label(text, "muted");
    result->setWordWrap(true);
    return result;
}

QFrame *panel()
{
    auto *result = new QFrame;
    result->setProperty("panel", true);
    return result;
}

QVBoxLayout *panelLayout(QWidget *parent, int margin = 16)
{
    auto *layout = new QVBoxLayout(parent);
    layout->setContentsMargins(margin, margin, margin, margin);
    layout->setSpacing(10);
    return layout;
}

QString siteName(const AtomSite &atom, int index)
{
    return atom.label.empty() ? QStringLiteral("%1%2").arg(QString::fromStdString(atom.symbol)).arg(index + 1)
                              : QString::fromStdString(atom.label);
}

}

MainWindow::MainWindow()
    : rotationSensitivity_(std::clamp(
          QSettings().value(rotationSensitivityKey, CrystalView::defaultRotationSensitivity).toDouble(),
          minimumRotationSensitivity, maximumRotationSensitivity)),
      candidateRatio_(std::clamp(QSettings().value(candidateRatioKey, defaultBondRatio).toDouble(),
                                 minCandidateRatio, maxCandidateRatio))
{
    const auto name = QCoreApplication::applicationName();
    setWindowTitle(name + QStringLiteral(" · 晶体拓扑工作台"));
    resize(1220, 760);

    auto *root = new QWidget;
    root->setObjectName(QStringLiteral("workspace"));
    setCentralWidget(root);
    root->setStyleSheet(QStringLiteral(R"(
        QWidget#workspace { background: #eef3f7; color: #142b42; }
        QLabel, QCheckBox, QComboBox, QTableWidget, QPushButton { color: #142b42; }
        QFrame[panel="true"] { background: #ffffff; border: 1px solid #d6e0ea; border-radius: 10px; }
        QLabel[role="brand"] { color: #173552; font-size: 27px; font-weight: 700; }
        QLabel[role="title"] { font-size: 19px; font-weight: 700; }
        QLabel[role="heading"] { color: #14344f; font-size: 14px; font-weight: 700; }
        QLabel[role="muted"] { color: #475f76; }
        QLabel[role="tag"] { background: #e5f2fa; color: #245372; border-radius: 8px; padding: 5px 9px; }
        QLabel[role="count"] { color: #225e86; font-size: 21px; font-weight: 700; }
        QPushButton, QComboBox { background: #f6f9fc; border: 1px solid #cbd9e7; border-radius: 6px; padding: 6px 9px; }
        QPushButton:hover, QComboBox:hover { background: #e6f2fb; border-color: #84abc9; }
        QPushButton:focus, QComboBox:focus { border-color: #3275a3; }
        QPushButton[role="mode"] { font-size: 15px; font-weight: 600; padding: 9px 4px; }
        QPushButton[role="mode"]:checked { background: #235e85; color: white; border-color: #235e85; }
        QPushButton[role="mode"]:checked:focus { border-color: #76c6f5; }
        QPushButton[role="algorithm"] { background: #235e85; color: white; border-color: #235e85; font-weight: 600; padding: 9px; }
        QPushButton[role="algorithm"]:hover { background: #1a4d70; }
        QPushButton[role="algorithm"]:focus { border-color: #76c6f5; }
        QPushButton[role="algorithm"]:disabled { background: #edf1f5; color: #6e7f90; border-color: #d6e0ea; }
        QPushButton:disabled, QPushButton[role="mode"]:disabled, QComboBox:disabled {
            background: #edf1f5; color: #798895; border-color: #d6e0ea; }
        QCheckBox:disabled { color: #798895; }
        QLabel#wordmark { color: #214d68; font-family: Georgia, serif; font-size: 56px;
                          font-weight: bold; font-style: italic; }
        QPlainTextEdit#output { background: #ffffff; color: #142b42; border: 1px solid #235e85;
                                border-radius: 8px; padding: 6px; selection-background-color: #285e85;
                                selection-color: white; }
        QCheckBox { spacing: 8px; padding: 2px 3px; }
        QCheckBox::indicator { width: 15px; height: 15px; margin: 0; padding: 0;
            background: white; border: 1px solid #8496a5; border-radius: 2px; }
        QCheckBox::indicator:checked { background: #235e85; border-color: #235e85; }
        QCheckBox::indicator:disabled:checked { background: #a4b0bb; border-color: #a4b0bb; }
        QToolButton[role="expand"] { background: transparent; padding: 0; border: 0; }
        QToolButton[role="expand"]:hover, QToolButton[role="expand"]:focus { background: #e6f2fb; }
        QWidget#orbitList { background: white; }
        QSlider[role="coordinate"]::groove:horizontal { height: 5px; background: #d7e3ec; border-radius: 2px; }
        QSlider[role="coordinate"]::sub-page:horizontal { background: #487a9e; border-radius: 2px; }
        QSlider[role="coordinate"]::handle:horizontal { width: 14px; margin: -5px 0; background: #235e85; border-radius: 7px; }
        QPushButton[role="displayTask"]:focus { border-color: #3275a3; }
        QPushButton[role="displayTask"]:enabled:hover { border-color: #173552; }
        QPushButton[role="mode"]:unchecked { border: 1px solid #b6c7d5; }
        QTabWidget::pane { border: 0; }
        QTabBar::tab { color: #475f76; padding: 8px 12px; border-bottom: 2px solid #e6edf4; }
        QTabBar::tab:selected { color: #184c72; border-color: #3a89bc; }
        QTableWidget { background: #ffffff; alternate-background-color: #f2f7fa; border: 0; selection-background-color: #265e85; }
        QHeaderView::section { color: #475f76; background: #f2f7fa; border: 0; padding: 6px; }
        QSplitter::handle { background: #eef3f7; }
        QSplitter#inspectorSplit::handle:vertical { background: #d6e0ea; margin: 3px 0; }
        QSplitter#inspectorSplit::handle:vertical:hover { background: #487a9e; }
    )"));

    auto *workspace = panelLayout(root, 18);
    auto *header = new QHBoxLayout;
    header->setSpacing(15);
    settings_ = new QPushButton(QStringLiteral("设置"));
    header->addWidget(settings_);
    header->addWidget(label(name, "brand"));
    header->addWidget(label(QStringLiteral("晶体拓扑工作台"), "muted"));
    header->addStretch();
    header->addWidget(label(QStringLiteral("课程实验 · v0.1"), "tag"));
    workspace->addLayout(header);

    auto *splitter = new QSplitter(Qt::Horizontal);
    splitter->setChildrenCollapsible(false);
    splitter->setHandleWidth(10);
    workspace->addWidget(splitter, 1);

    auto *library = panel();
    library->setMinimumWidth(224);
    auto *libraryLayout = panelLayout(library);
    libraryLayout->addWidget(label(QStringLiteral("晶体结构"), "heading"));
    structures_ = new QComboBox;
    structures_->setObjectName(QStringLiteral("structures"));
    structures_->setAccessibleName(QStringLiteral("晶体结构"));
    structures_->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
    structures_->setPlaceholderText(QStringLiteral("尚未导入晶体"));
    structures_->setContextMenuPolicy(Qt::CustomContextMenu);
    structures_->view()->viewport()->installEventFilter(this);
    libraryLayout->addWidget(structures_);
    auto *importCifButton = new QPushButton(QStringLiteral("导入 CIF…"));
    libraryLayout->addWidget(importCifButton);
    composition_ = paragraph({});
    libraryLayout->addWidget(composition_);
    libraryLayout->addSpacing(12);

    structureControls_ = new QWidget;
    auto *controlsLayout = panelLayout(structureControls_, 0);
    libraryLayout->addWidget(structureControls_, 1);
    auto *modes = new QButtonGroup(structureControls_);
    auto *modeBar = new QHBoxLayout;
    modeBar->setSpacing(5);
    const std::array<QString, 3> modeNames{QStringLiteral("显示"), QStringLiteral("算法"), QStringLiteral("创造")};
    for (int index = 0; index < static_cast<int>(modeNames.size()); ++index) {
        auto *button = new QPushButton(modeNames[index]);
        button->setProperty("role", "mode");
        button->setCheckable(true);
        modes->addButton(button, index);
        modeBar->addWidget(button, 1);
    }
    modes->button(0)->setChecked(true);
    controlsLayout->addLayout(modeBar);

    auto *pages = new QStackedWidget;
    auto *displayPage = new QWidget;
    displayPage->setObjectName(QStringLiteral("displayOptions"));
    displayPage->setStyleSheet(QStringLiteral("QWidget#displayOptions { background: white; }"));
    auto *displayLayout = panelLayout(displayPage, 0);
    displayLayout->addSpacing(4);
    auto *atoms = new DisplayCheckBox(QStringLiteral("显示原子"));
    showBonds_ = new DisplayCheckBox(QStringLiteral("显示键"));
    auto *cellFrame = new DisplayCheckBox(QStringLiteral("显示晶胞边框"));
    auto *externalNeighbors = new DisplayCheckBox(QStringLiteral("显示晶胞外关联原子"));
    auto *polyhedra = new DisplayCheckBox(QStringLiteral("显示配位多面体"));
    auto *labels = new DisplayCheckBox(QStringLiteral("显示元素符号"));
    atoms->setChecked(true);
    showBonds_->setChecked(true);
    cellFrame->setChecked(true);
    const auto addTypeList = [displayLayout](QCheckBox *master, const QString &name, const QString &objectName) {
        auto *row = new QHBoxLayout;
        auto *expand = new QToolButton;
        expand->setProperty("role", "expand");
        expand->setFixedSize(22, 22);
        expand->setObjectName(objectName + QStringLiteral("Expand"));
        expand->setCheckable(true);
        row->addWidget(master);
        row->addStretch();
        row->addWidget(expand);
        displayLayout->addLayout(row);
        auto *list = new QListWidget;
        list->setFrameShape(QFrame::NoFrame);
        list->setMouseTracking(true);
        list->setItemDelegate(new TypeFilterDelegate(list));
        list->setObjectName(objectName);
        list->setAccessibleName(name);
        list->setAlternatingRowColors(true);
        list->setSelectionMode(QAbstractItemView::NoSelection);
        list->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
        list->setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
        list->setUniformItemSizes(true);
        list->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Fixed);
        list->setMinimumWidth(0);
        auto *indent = new QHBoxLayout;
        indent->setContentsMargins(12, 0, 0, 0);
        indent->addWidget(list);
        displayLayout->addLayout(indent);
        const auto updateList = [master, expand, list, name] {
            const bool open = master->isChecked() && expand->isChecked();
            expand->setEnabled(master->isChecked());
            expand->setArrowType(open ? Qt::DownArrow : Qt::RightArrow);
            const QString action = (open ? QStringLiteral("收起") : QStringLiteral("展开")) + name;
            expand->setToolTip(action);
            expand->setAccessibleName(action);
            list->setVisible(open);
        };
        QObject::connect(master, &QCheckBox::toggled, list, updateList);
        QObject::connect(expand, &QToolButton::toggled, list, updateList);
        updateList();
        return list;
    };
    displayLayout->addWidget(externalNeighbors);
    atomTypes_ = addTypeList(atoms, QStringLiteral("对称等价原子类型"), QStringLiteral("atomTypes"));
    bondTypes_ = addTypeList(showBonds_, QStringLiteral("对称等价键类型"), QStringLiteral("bondTypes"));
    for (auto *option : {cellFrame, polyhedra, labels}) {
        displayLayout->addWidget(option);
    }
    displayLayout->addWidget(paragraph(QStringLiteral("取消勾选键类型会从图中去除这些边；关闭「显示键」仅隐藏连线，并恢复全部边。")));
    auto *measureRow = new QHBoxLayout;
    auto *distance = new QPushButton(QStringLiteral("原子间距"));
    auto *angle = new QPushButton(QStringLiteral("夹角"));
    measureRow->addWidget(distance);
    measureRow->addWidget(angle);
    displayLayout->addLayout(measureRow);
    auto *checkSymmetry = new QPushButton(QStringLiteral("检查空间群"));
    for (auto *task : {distance, angle, checkSymmetry}) {
        task->setProperty("role", "displayTask");
    }
    saveSymmetry_ = new QPushButton(QStringLiteral("保存"));
    saveSymmetry_->setToolTip(QStringLiteral("将修订后的独立位点和等效位置另存为 CIF"));
    displayLayout->addWidget(checkSymmetry);
    displayLayout->addWidget(saveSymmetry_);
    connect(checkSymmetry, &QPushButton::clicked, this, [this, checkSymmetry] {
        inspectSpaceGroup();
        checkSymmetry->clearFocus();
    });
    connect(saveSymmetry_, &QPushButton::clicked, this, [this] { saveCif(CifVersion::RevisedSymmetry); });
    displayLayout->addStretch();
    auto *displayScroll = new QScrollArea;
    displayScroll->setFrameShape(QFrame::NoFrame);
    displayScroll->setWidgetResizable(true);
    displayScroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    displayScroll->setWidget(displayPage);
    pages->addWidget(displayScroll);

    auto *algorithmPage = new QWidget;
    auto *algorithmLayout = panelLayout(algorithmPage, 0);
    algorithmLayout->addSpacing(4);
    algorithmLayout->addWidget(label(QStringLiteral("图算法"), "heading"));
    findRing_ = new QPushButton(QStringLiteral("最短环检测"));
    findRing_->setObjectName(QStringLiteral("findRing"));
    findRing_->setProperty("role", "algorithm");
    findRing_->setEnabled(false);
    algorithmLayout->addWidget(findRing_);
    ringNavigation_ = new QWidget;
    auto *navigationLayout = panelLayout(ringNavigation_, 0);
    navigationLayout->setSpacing(4);
    ringFamilySelector_ = new QComboBox;
    ringFamilySelector_->setObjectName(QStringLiteral("ringFamilies"));
    ringFamilySelector_->setAccessibleName(QStringLiteral("最短环族"));
    navigationLayout->addWidget(ringFamilySelector_);
    connect(ringFamilySelector_, &QComboBox::currentIndexChanged, this, [this](int family) {
        if (family >= 0) {
            showRing(0);
        }
    });
    auto *ringButtons = new QHBoxLayout;
    ringButtons->setSpacing(4);
    previousRing_ = new QPushButton(QStringLiteral("上一个环"));
    nextRing_ = new QPushButton(QStringLiteral("下一个环"));
    ringButtons->addWidget(previousRing_);
    ringButtons->addWidget(nextRing_);
    navigationLayout->addLayout(ringButtons);
    ringPosition_ = label({}, "muted");
    ringPosition_->setAlignment(Qt::AlignCenter);
    navigationLayout->addWidget(ringPosition_);
    algorithmLayout->addWidget(ringNavigation_);
    connect(previousRing_, &QPushButton::clicked, this, [this] { showRing(ringIndex_ - 1); });
    connect(nextRing_, &QPushButton::clicked, this, [this] { showRing(ringIndex_ + 1); });
    algorithmLayout->addWidget(paragraph(
        QStringLiteral("单击选择一个原子，搜索包含它的最短环（最多 %1 元）。").arg(maxRingSize)));
    algorithmLayout->addSpacing(8);
    auto *findComponents = new QPushButton(QStringLiteral("连通分量检测"));
    findComponents->setProperty("role", "algorithm");
    algorithmLayout->addWidget(findComponents);
    algorithmLayout->addWidget(paragraph(QStringLiteral("分析整个结构的跨晶胞连接，区分离散基团、链、层和三维骨架。")));
    exploreNeighbors_ = new QPushButton(QStringLiteral("近邻逐层展开（BFS）"));
    exploreNeighbors_->setProperty("role", "mode");
    exploreNeighbors_->setCheckable(true);
    algorithmLayout->addWidget(exploreNeighbors_);
    layerControls_ = new QWidget;
    auto *layers = panelLayout(layerControls_, 0);
    layerStatus_ = paragraph({});
    layerStatus_->setObjectName(QStringLiteral("bfsLayerStatus"));
    layers->addWidget(layerStatus_);
    auto *depthButtons = new QHBoxLayout;
    lessDepth_ = new QPushButton(QStringLiteral("减少一层"));
    moreDepth_ = new QPushButton(QStringLiteral("增加一层"));
    depthButtons->addWidget(lessDepth_);
    depthButtons->addWidget(moreDepth_);
    layers->addLayout(depthButtons);
    layerControls_->hide();
    algorithmLayout->addWidget(layerControls_);
    connect(exploreNeighbors_, &QPushButton::toggled, this, [this](bool enabled) {
        layerControls_->setVisible(enabled);
        if (enabled) {
            view_->beginMeasurement(CrystalView::Measurement::None);
        } else {
            neighborhood_ = {};
            view_->setNeighborhood({});
        }
    });
    connect(lessDepth_, &QPushButton::clicked, this, [this] { showNeighborhood(depth_ - 1); });
    connect(moreDepth_, &QPushButton::clicked, this, [this] { showNeighborhood(depth_ + 1); });
    algorithmLayout->addStretch();
    auto *algorithmScroll = new QScrollArea;
    algorithmScroll->setFrameShape(QFrame::NoFrame);
    algorithmScroll->setWidgetResizable(true);
    algorithmScroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    algorithmPage->setStyleSheet(QStringLiteral("QWidget#algorithmOptions { background: white; }"));
    algorithmPage->setObjectName(QStringLiteral("algorithmOptions"));
    algorithmScroll->setWidget(algorithmPage);
    pages->addWidget(algorithmScroll);

    auto *creationPage = new QWidget;
    auto *creationLayout = panelLayout(creationPage, 0);
    creationLayout->addSpacing(4);
    creationLayout->addWidget(label(QStringLiteral("位点坐标"), "heading"));
    creationMode_ = new QPushButton(QStringLiteral("创造模式"));
    creationMode_->setCheckable(true);
    creationMode_->setProperty("role", "mode");
    creationLayout->addWidget(creationMode_);
    auto *saveEdited = new QPushButton(QStringLiteral("另存为 CIF"));
    creationLayout->addWidget(saveEdited);
    connect(saveEdited, &QPushButton::clicked, this, [this] { saveCif(CifVersion::Edited); });
    orbitLabel_ = paragraph({});
    orbitLabel_->setTextFormat(Qt::PlainText);
    creationLayout->addWidget(orbitLabel_);
    orbitScroll_ = new QScrollArea;
    orbitScroll_->setFrameShape(QFrame::NoFrame);
    orbitScroll_->setWidgetResizable(true);
    orbitScroll_->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    orbitScroll_->hide();
    creationLayout->addWidget(orbitScroll_, 1);
    creationLayout->setAlignment(Qt::AlignTop);
    pages->addWidget(creationPage);
    connect(pages, &QStackedWidget::currentChanged, this, [this, pages, creationPage](int) {
        exploreNeighbors_->setChecked(false);
        const bool leavingCreation = creationPageActive_;
        creationPageActive_ = pages->currentWidget() == creationPage;
        creationMode_->setChecked(false);
        if (creationPageActive_) {
            if (view_->isMeasuring() || !view_->measurementAtoms().empty())
                view_->beginMeasurement(CrystalView::Measurement::None);
            view_->setHighlightedRing({});
            refreshSelection();
        } else if (leavingCreation && active_) {
            refreshTypeFilters();
        }
    });
    connect(creationMode_, &QPushButton::toggled, this, [this](bool on) {
        view_->setCreationMode(on);
        if (on) {
            populateOrbitEditors();
        } else {
            delete orbitScroll_->takeWidget();
            orbitEditors_.clear();
        }
        orbitScroll_->setVisible(on);
        orbitLabel_->setVisible(!on);
        refreshCreation(false);
    });
    connect(modes, &QButtonGroup::idClicked, pages, &QStackedWidget::setCurrentIndex);
    controlsLayout->addWidget(pages, 1);
    splitter->addWidget(library);

    auto *viewer = panel();
    auto *viewerFrame = panelLayout(viewer, 12);
    viewerPages_ = new QStackedWidget;
    viewerFrame->addWidget(viewerPages_);
    auto *wordmark = new QLabel(name);
    wordmark->setObjectName(QStringLiteral("wordmark"));
    wordmark->setAlignment(Qt::AlignCenter);
    viewerPages_->addWidget(wordmark);
    auto *crystalPage = new QWidget;
    viewerPages_->addWidget(crystalPage);
    auto *viewerLayout = panelLayout(crystalPage, 0);
    auto *viewHeader = new QHBoxLayout;
    auto *viewTitles = new QVBoxLayout;
    viewTitles->setSpacing(3);
    structureTitle_ = label({}, "title");
    structureTitle_->setTextFormat(Qt::PlainText);
    structureTitle_->setWordWrap(true);
    viewTitles->addWidget(structureTitle_);
    viewTitles->addWidget(label(QStringLiteral("三维晶胞 · 正交投影"), "muted"));
    viewHeader->addLayout(viewTitles);
    viewHeader->addStretch();
    view_ = new CrystalView;
    for (bool reciprocal : {false, true}) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            QString name(QStringLiteral("abc").at(axis));
            if (reciprocal) {
                name += QLatin1Char('*');
            }
            auto *button = new QToolButton;
            button->setText(name);
            button->setToolTip(QStringLiteral("从 +%1 方向看向晶胞中心").arg(name));
            viewHeader->addWidget(button);
            connect(button, &QToolButton::clicked, view_, [this, axis, reciprocal] {
                view_->viewAlongAxis(axis, reciprocal);
            });
        }
    }
    auto *reset = new QPushButton(QStringLiteral("重置视角"));
    viewHeader->addWidget(reset);
    viewerLayout->addLayout(viewHeader);
    view_->setRotationSensitivity(rotationSensitivity_);
    viewerLayout->addWidget(view_, 1);
    auto *viewFooter = new QHBoxLayout;
    legend_ = label({});
    legend_->setTextFormat(Qt::RichText);
    viewFooter->addWidget(legend_);
    viewFooter->addStretch();
    viewFooter->addWidget(label(QStringLiteral("拖动旋转 · 滚轮缩放 · 单击选原子"), "muted"));
    viewerLayout->addLayout(viewFooter);
    splitter->addWidget(viewer);

    auto *inspector = panel();
    inspector->setMinimumWidth(260);
    auto *inspectorLayout = panelLayout(inspector);
    inspectorLayout->addWidget(label(QStringLiteral("原子检查器"), "heading"));
    siteDetails_ = paragraph({});
    siteDetails_->setTextFormat(Qt::PlainText);
    inspectorLayout->addWidget(siteDetails_);

    auto *tabs = new QTabWidget;
    auto *analysis = new QWidget;
    auto *analysisLayout = panelLayout(analysis, 0);
    analysisLayout->addSpacing(5);
    analysisLayout->addWidget(label(QStringLiteral("配位序列 · BFS"), "heading"));
    analysisLayout->addWidget(paragraph(QStringLiteral("按最少连接步数分层，统计每层首次到达的原子。计数包含跨晶胞的近邻。")));
    auto *shells = new QHBoxLayout;
    shells->setSpacing(7);
    for (std::size_t shell = 0; shell < shellValues_.size(); ++shell) {
        auto *card = panel();
        auto *cardLayout = panelLayout(card, 6);
        cardLayout->setSpacing(2);
        shellValues_[shell] = label({}, "count");
        shellValues_[shell]->setAlignment(Qt::AlignCenter);
        auto *caption = label(QStringLiteral("第 %1 层").arg(shell + 1), "muted");
        caption->setAlignment(Qt::AlignCenter);
        cardLayout->addWidget(shellValues_[shell]);
        cardLayout->addWidget(caption);
        shells->addWidget(card, 1);
    }
    analysisLayout->addLayout(shells);
    analysisLayout->addStretch();
    tabs->addTab(analysis, QStringLiteral("图分析"));

    siteTable_ = new QTableWidget(0, 4);
    siteTable_->setHorizontalHeaderLabels({QStringLiteral("位点"), QStringLiteral("x"),
                                          QStringLiteral("y"), QStringLiteral("z")});
    siteTable_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    siteTable_->verticalHeader()->hide();
    siteTable_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    siteTable_->setSelectionBehavior(QAbstractItemView::SelectRows);
    siteTable_->setSelectionMode(QAbstractItemView::SingleSelection);
    siteTable_->setAlternatingRowColors(true);
    siteTable_->setShowGrid(false);
    siteTable_->setAccessibleName(QStringLiteral("原子位点及分数坐标"));
    tabs->addTab(siteTable_, QStringLiteral("位点表"));
    auto *inspectorSplit = new QSplitter(Qt::Vertical);
    inspectorSplit->setObjectName(QStringLiteral("inspectorSplit"));
    inspectorSplit->setChildrenCollapsible(false);
    inspectorSplit->setHandleWidth(10);
    inspectorSplit->addWidget(tabs);
    inspectorLayout->addWidget(inspectorSplit, 1);

    auto *terminal = new QWidget;
    auto *terminalLayout = panelLayout(terminal, 0);
    terminalLayout->setSpacing(6);
    auto *outputHeader = new QHBoxLayout;
    outputHeader->addWidget(label(QStringLiteral("输出终端"), "heading"));
    auto *clearOutput = new QPushButton(QStringLiteral("清空"));
    outputHeader->addWidget(clearOutput);
    outputHeader->addStretch();
    terminalLayout->addLayout(outputHeader);
    output_ = new QPlainTextEdit;
    output_->setObjectName(QStringLiteral("output"));
    output_->setAccessibleName(QStringLiteral("输出终端"));
    output_->setReadOnly(true);
    output_->setMaximumBlockCount(300);
    output_->setPlaceholderText(QStringLiteral("算法结果将显示在这里。"));
    output_->setMinimumHeight(94);
    terminalLayout->addWidget(output_, 1);
    inspectorSplit->addWidget(terminal);
    inspectorSplit->setSizes({240, 300});
    connect(clearOutput, &QPushButton::clicked, output_, &QPlainTextEdit::clear);
    splitter->addWidget(inspector);
    splitter->setSizes({224, 634, 306});
    splitter->setStretchFactor(1, 1);

    workspace->addWidget(label(QStringLiteral("细线：晶胞边框    |    双击空白取消选中    |    图分析计入周期镜像"), "muted"));

    connect(settings_, &QPushButton::clicked, this, &MainWindow::openSettings);
    connect(structures_, &QComboBox::currentIndexChanged, this, &MainWindow::activateStructure);
    connect(structures_, &QWidget::customContextMenuRequested, this, [this](QPoint point) {
        structureMenu(structures_->currentIndex(), structures_->mapToGlobal(point));
    });
    connect(importCifButton, &QPushButton::clicked, this, &MainWindow::importStructure);
    connect(atoms, &QCheckBox::toggled, view_, &CrystalView::setShowAtoms);
    connect(atoms, &QCheckBox::toggled, labels, &QWidget::setEnabled);
    connect(showBonds_, &QCheckBox::toggled, this, [this](bool show) {
        view_->setShowConnections(show);
        active_->model.setBondFilterActive(show);
        refreshBondAnalysis();
    });
    connect(atomTypes_, &QListWidget::itemChanged, this, [this](QListWidgetItem *item) {
        const auto type = static_cast<std::size_t>(atomTypes_->row(item));
        active_->visibleAtoms[type] = item->checkState() == Qt::Checked;
        view_->setAtomTypeVisible(type, active_->visibleAtoms[type]);
    });
    connect(bondTypes_, &QListWidget::itemChanged, this, [this](QListWidgetItem *item) {
        active_->model.setBondTypeEnabled(static_cast<std::size_t>(bondTypes_->row(item)), item->checkState() == Qt::Checked);
        refreshBondAnalysis();
    });
    connect(labels, &QCheckBox::toggled, view_, &CrystalView::setShowLabels);
    connect(cellFrame, &QCheckBox::toggled, view_, &CrystalView::setShowCellFrame);
    connect(externalNeighbors, &QCheckBox::toggled, view_, &CrystalView::setShowExternalNeighbors);
    connect(polyhedra, &QCheckBox::toggled, view_, &CrystalView::setShowPolyhedra);
    connect(reset, &QPushButton::clicked, view_, &CrystalView::resetCamera);
    connect(view_, &CrystalView::selectionChanged, this, &MainWindow::refreshSelection);
    connect(view_, &CrystalView::atomDragged, this, [this](Coordinates change) { editCoordinates(change); });
    connect(distance, &QPushButton::clicked, this, [this] {
        view_->beginMeasurement(CrystalView::Measurement::Distance);
        output_->appendPlainText(QStringLiteral("原子间距 · 请选择两个原子，双击空白处取消。"));
    });
    connect(angle, &QPushButton::clicked, this, [this] {
        view_->beginMeasurement(CrystalView::Measurement::Angle);
        output_->appendPlainText(QStringLiteral("夹角 · 请依次选择 A、B、C，第二个原子 B 为顶点。双击空白处取消。"));
    });
    connect(view_, &CrystalView::measurementAtomPicked, this, &MainWindow::reportMeasurement);
    const auto releaseMeasurementFocus = [distance, angle] {
        distance->clearFocus();
        angle->clearFocus();
    };
    connect(view_, &CrystalView::measurementAtomPicked, this, [releaseMeasurementFocus](bool complete) {
        if (complete) {
            releaseMeasurementFocus();
        }
    });
    connect(view_, &CrystalView::selectionChanged, this, [this, releaseMeasurementFocus] {
        if (!view_->isMeasuring()) {
            releaseMeasurementFocus();
        }
    });
    connect(findRing_, &QPushButton::clicked, this, &MainWindow::detectShortestRing);
    connect(findComponents, &QPushButton::clicked, this, &MainWindow::detectPeriodicComponents);
    connect(siteTable_, &QTableWidget::cellClicked, this, [this](int row) {
        view_->selectSite(row);
    });
    connect(siteTable_, &QTableWidget::cellActivated, this, [this](int row) {
        view_->selectSite(row);
    });

    activateStructure(-1);
}

void MainWindow::openSettings()
{
    QDialog dialog(this);
    dialog.setWindowTitle(QStringLiteral("设置"));
    auto *layout = panelLayout(&dialog);
    dialog.setMinimumWidth(390);
    auto *form = new QFormLayout;
    auto *sensitivity = new QDoubleSpinBox;
    sensitivity->setRange(minimumRotationSensitivity, maximumRotationSensitivity);
    sensitivity->setSingleStep(0.05);
    sensitivity->setSuffix(QStringLiteral(" °/像素"));
    sensitivity->setValue(rotationSensitivity_);
    form->addRow(QStringLiteral("鼠标旋转灵敏度"), sensitivity);
    auto *ratio = new QDoubleSpinBox;
    ratio->setObjectName(QStringLiteral("candidateRatio"));
    ratio->setRange(minCandidateRatio, maxCandidateRatio);
    ratio->setSingleStep(0.01);
    ratio->setValue(candidateRatio_);
    form->addRow(QStringLiteral("原子间距 / 共价半径之和（上限）"), ratio);
    layout->addLayout(form);
    layout->addWidget(paragraph(QStringLiteral("调整上限会按当前坐标重新搜索所有已导入晶体的候选键。比值超过 %1 的候选键默认关闭，可在「显示键」中勾选。")
        .arg(automaticBondRatio, 0, 'f', 2)));

    auto *buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
    buttons->button(QDialogButtonBox::Ok)->setText(QStringLiteral("确定"));
    buttons->button(QDialogButtonBox::Cancel)->setText(QStringLiteral("取消"));
    auto *restore = buttons->addButton(QStringLiteral("恢复默认"), QDialogButtonBox::ResetRole);
    connect(restore, &QPushButton::clicked, sensitivity, [sensitivity, ratio] {
        sensitivity->setValue(CrystalView::defaultRotationSensitivity);
        ratio->setValue(defaultBondRatio);
    });
    connect(buttons, &QDialogButtonBox::accepted, &dialog, &QDialog::accept);
    connect(buttons, &QDialogButtonBox::rejected, &dialog, &QDialog::reject);
    layout->addWidget(buttons);
    if (dialog.exec() == QDialog::Accepted) {
        if (ratio->value() != candidateRatio_) {
            std::vector<CrystalModel> rebuilt;
            try {
                rebuilt.reserve(imports_.size());
                for (const auto &entry : imports_)
                    rebuilt.push_back(entry->model.withBondRatio(ratio->value()));
            } catch (const std::exception &error) {
                QMessageBox::warning(this, QStringLiteral("无法更新候选键"),
                    QStringLiteral("请调低比值上限。\n%1").arg(QString::fromUtf8(error.what())));
                return;
            }
            for (std::size_t i = 0; i < imports_.size(); ++i)
                imports_[i]->model = std::move(rebuilt[i]);
            candidateRatio_ = ratio->value();
            QSettings().setValue(candidateRatioKey, candidateRatio_);
            if (active_) {
                refreshTypeFilters();
                refreshBondAnalysis();
                output_->appendPlainText(QStringLiteral("[%1] 候选键比值上限 %2，共 %3 种候选键。")
                    .arg(structures_->currentText()).arg(candidateRatio_, 0, 'f', 2).arg(active_->model.bondTypes().size()));
            }
        }
        rotationSensitivity_ = sensitivity->value();
        view_->setRotationSensitivity(rotationSensitivity_);
        QSettings().setValue(rotationSensitivityKey, rotationSensitivity_);
    }
}

bool MainWindow::eventFilter(QObject *object, QEvent *event)
{
    if (structures_ && object == structures_->view()->viewport()
        && (event->type() == QEvent::MouseButtonPress || event->type() == QEvent::MouseButtonRelease)) {
        auto *mouse = static_cast<QMouseEvent *>(event);
        if (mouse->button() == Qt::RightButton) {
            if (event->type() == QEvent::MouseButtonRelease) {
                const int row = structures_->view()->indexAt(mouse->position().toPoint()).row();
                const QPoint position = mouse->globalPosition().toPoint();
                if (row >= 0) {
                    structures_->hidePopup();
                    structureMenu(row, position);
                }
            }
            return true;
        }
    }
    return QMainWindow::eventFilter(object, event);
}

void MainWindow::structureMenu(int row, const QPoint &position)
{
    if (row < 0 || row >= static_cast<int>(imports_.size())) {
        return;
    }
    QMenu menu(this);
    auto *remove = menu.addAction(QStringLiteral("移除导入晶体"));
    if (menu.exec(position) != remove) {
        return;
    }
    const auto &entry = *imports_[row];
    QMessageBox confirm(QMessageBox::Question, QStringLiteral("移除导入晶体"),
                        QStringLiteral("从本次会话移除 %1？\n%2").arg(entry.formula, entry.path),
                        QMessageBox::Yes | QMessageBox::Cancel, this);
    confirm.setTextFormat(Qt::PlainText);
    confirm.button(QMessageBox::Yes)->setText(QStringLiteral("移除"));
    confirm.button(QMessageBox::Cancel)->setText(QStringLiteral("取消"));
    confirm.setDefaultButton(QMessageBox::Cancel);
    if (confirm.exec() != QMessageBox::Yes) {
        return;
    }
    const QSignalBlocker blocker(structures_);
    auto removed = std::move(imports_[row]);
    imports_.erase(imports_.begin() + row);
    structures_->removeItem(row);
    updateEntryLabels(removed->formula);
    if (removed.get() == active_) {
        activateStructure(structures_->currentIndex());
    }
}

void MainWindow::updateEntryLabels(const QString &formula)
{
    const bool shared = std::count_if(imports_.begin(), imports_.end(), [&](const auto &entry) {
        return entry->formula == formula;
    }) > 1;
    for (int row = 0; row < structures_->count(); ++row) {
        const auto &entry = *imports_[row];
        if (entry.formula == formula) {
            structures_->setItemText(row, shared ? QStringLiteral("%1 · %2").arg(formula, QFileInfo(entry.path).fileName())
                                                  : formula);
        }
    }
}

void MainWindow::importStructure()
{
    // The portable distribution keeps CIF examples next to the application folder.
    const QDir examples(QCoreApplication::applicationDirPath() + QStringLiteral("/../CIF"));
    const auto paths = QFileDialog::getOpenFileNames(this, QStringLiteral("导入 CIF"),
        examples.exists() ? examples.absolutePath() : QDir::homePath(),
        QStringLiteral("晶体结构 (*.cif);;所有文件 (*)"));
    for (const auto &path : paths) {
        importFile(path);
    }
}

void MainWindow::importFile(const QString &path)
{
    QFile file(path);
    try {
        if (!file.open(QIODevice::ReadOnly)) {
            throw std::runtime_error(file.errorString().toStdString());
        }
        if (file.size() > 8 * 1024 * 1024) {
            throw std::runtime_error("CIF exceeds 8 MiB");
        }
        const auto contents = file.readAll();
        if (file.error() != QFileDevice::NoError) {
            throw std::runtime_error(file.errorString().toStdString());
        }
        auto imported = importCif({contents.constData(), static_cast<std::size_t>(contents.size())}, candidateRatio_);
        const auto formula = QString::fromStdString(imported.model.reducedFormula());
        const auto filename = QFileInfo(path).fileName();
        std::vector<bool> visible(imported.model.atomTypeRepresentatives().size(), true);
        imports_.push_back(std::make_unique<Entry>(Entry{std::move(imported), path, formula, std::move(visible), std::nullopt}));
        const int row = static_cast<int>(imports_.size()) - 1;
        {
            const QSignalBlocker blocker(structures_);
            structures_->addItem(formula);
            updateEntryLabels(formula);
            structures_->setItemData(row, path, Qt::ToolTipRole);
            structures_->setCurrentIndex(row);
        }
        activateStructure(row);
        const auto &model = active_->model;
        const auto enabledTypes = std::count_if(model.bondTypes().begin(), model.bondTypes().end(),
            [](const BondType &bond) { return bond.enabledByDefault; });
        output_->appendPlainText(QStringLiteral("[%1 · %2] 已导入 CIF 数据块 %3：%4 个位点，%5 个对称操作。\n"
                                                "对称来源：%6\n候选近邻：共价半径之和 × %10\n"
                                                "对称分组：%7 种原子、%8 种候选键，默认勾选 %9 种。")
            .arg(formula, filename, QString::fromStdString(active_->blockName))
            .arg(model.sites().size()).arg(active_->operationCount)
            .arg(QString::fromStdString(active_->symmetrySource))
            .arg(model.atomTypeRepresentatives().size()).arg(model.bondTypes().size()).arg(enabledTypes)
            .arg(candidateRatio_, 0, 'f', 2));
        if (active_->hasPartialOccupancy) {
            output_->appendPlainText(QStringLiteral("注意：部分占位按存在处理，分析未建模无序。"));
        }
    } catch (const std::exception &error) {
        QMessageBox message(QMessageBox::Warning, QStringLiteral("CIF 导入失败"),
                            path + QLatin1Char('\n') + QString::fromUtf8(error.what()), QMessageBox::Ok, this);
        message.setTextFormat(Qt::PlainText);
        message.exec();
    }
}

void MainWindow::activateStructure(int row)
{
    exploreNeighbors_->setChecked(false);
    creationMode_->setChecked(false);
    active_ = row < 0 ? nullptr : imports_.at(row).get();
    saveSymmetry_->setVisible(active_ && active_->symmetryCheck && !active_->symmetryCheck->revisedCif.empty());
    structures_->setEnabled(active_ != nullptr);
    structureControls_->setEnabled(active_ != nullptr);
    viewerPages_->setCurrentIndex(active_ ? 1 : 0);
    if (!active_) {
        view_->clearModel();
        structures_->setToolTip({});
        composition_->clear();
        structureTitle_->clear();
        legend_->clear();
        siteTable_->setRowCount(0);
        atomTypes_->clear();
        bondTypes_->clear();
        atomTypes_->setFixedHeight(0);
        bondTypes_->setFixedHeight(0);
        refreshSelection();
        return;
    }
    const auto &model = active_->model;
    const auto &lengths = model.cell().lengths();
    const auto &angles = model.cell().angles();
    structures_->setToolTip(active_->path);
    structureTitle_->setText(active_->formula);
    legend_->setTextFormat(Qt::PlainText);
    legend_->setText(QFileInfo(active_->path).fileName());
    composition_->setTextFormat(Qt::PlainText);
    composition_->setText(QStringLiteral("CIF · %1 个位点\n边长（Å）：%2 / %3 / %4\n晶轴角（°）：%5 / %6 / %7")
        .arg(model.sites().size()).arg(lengths[0]).arg(lengths[1]).arg(lengths[2])
        .arg(angles[0]).arg(angles[1]).arg(angles[2]));
    active_->model.setBondFilterActive(showBonds_->isChecked());
    refreshStructureView();
}

void MainWindow::refreshStructureView()
{
    const QSignalBlocker blocker(siteTable_);
    siteTable_->clearContents();
    siteTable_->setRowCount(static_cast<int>(active_->model.sites().size()));
    for (int row = 0; row < siteTable_->rowCount(); ++row) {
        const auto &site = active_->model.sites()[row];
        auto *siteItem = new QTableWidgetItem(siteName(site, row));
        siteItem->setToolTip(QStringLiteral("%1 · 占位率 %2").arg(QString::fromStdString(site.symbol))
                            .arg(site.occupancy));
        siteTable_->setItem(row, 0, siteItem);
        for (int axis = 0; axis < 3; ++axis) {
            auto *coordinate = new QTableWidgetItem(QString::number(site.fractional[axis], 'g', 8));
            coordinate->setTextAlignment(Qt::AlignCenter);
            siteTable_->setItem(row, axis + 1, coordinate);
        }
    }
    view_->setModel(active_->model);
    view_->resetCamera();
    refreshTypeFilters();
    refreshSelection();
}

void MainWindow::refreshTypeFilters()
{
    const QSignalBlocker atomBlocker(atomTypes_);
    const QSignalBlocker bondBlocker(bondTypes_);
    atomTypes_->clear();
    bondTypes_->clear();
    const auto addType = [](QListWidget *list, const QString &text, const QString &details, bool checkable = true) {
        auto *item = new QListWidgetItem(text, list);
        item->setToolTip(details);
        if (checkable) {
            item->setFlags(Qt::ItemIsEnabled | Qt::ItemIsUserCheckable);
            item->setCheckState(Qt::Checked);
        } else {
            item->setFlags(Qt::NoItemFlags);
        }
    };
    const auto &representatives = active_->model.atomTypeRepresentatives();
    std::vector<int> counts(representatives.size());
    for (std::size_t site = 0; site < active_->model.sites().size(); ++site) {
        ++counts[active_->model.atomType(site)];
    }
    const auto name = [this](std::size_t site) {
        return siteName(active_->model.sites()[site], static_cast<int>(site));
    };
    for (std::size_t type = 0; type < representatives.size(); ++type) {
        const auto site = representatives[type];
        const auto title = QStringLiteral("%1 · %2 位点").arg(name(site)).arg(counts[type]);
        addType(atomTypes_, QStringLiteral("%1. %2").arg(type + 1).arg(title),
                QStringLiteral("%1（%2）").arg(title, QString::fromStdString(active_->model.sites()[site].symbol)));
        if (!active_->visibleAtoms[type]) {
            atomTypes_->item(static_cast<int>(type))->setCheckState(Qt::Unchecked);
            view_->setAtomTypeVisible(type, false);
        }
    }
    const auto &bonds = active_->model.bondTypes();
    for (std::size_t type = 0; type < bonds.size(); ++type) {
        const auto &bond = bonds[type];
        const auto endpoints = QStringLiteral("%1–%2").arg(name(representatives[active_->model.atomType(bond.source)]),
                                                           name(representatives[active_->model.atomType(bond.target.site)]));
        const auto title = QStringLiteral("%1. %2 · %3 Å").arg(type + 1).arg(endpoints).arg(bond.distance, 0, 'f', 3);
        auto details = QStringLiteral("%1\n代表边：%2 → %3  [%4, %5, %6]\n每晶胞 %7 条等价边")
            .arg(title, name(bond.source), name(bond.target.site))
            .arg(bond.target.cell[0]).arg(bond.target.cell[1]).arg(bond.target.cell[2]).arg(bond.multiplicity);
        details += QStringLiteral("\n原子间距 / 共价半径之和 = %1").arg(active_->model.bondRatio(type), 0, 'f', 4);
        if (bond.extendedRange) {
            details += QStringLiteral("\n搜索时比值超过 %1，默认未勾选。").arg(automaticBondRatio, 0, 'f', 2);
        } else if (!bond.enabledByDefault) {
            details += QStringLiteral("\n局部配位提示两个中心之间的近接触，默认未勾选。勾选可将该类边加入图。");
        }
        addType(bondTypes_, title, details);
        if (!active_->model.bondTypeEnabled(type)) {
            bondTypes_->item(static_cast<int>(type))->setCheckState(Qt::Unchecked);
        }
    }
    if (bonds.empty()) {
        addType(bondTypes_, QStringLiteral("未推断出近邻键"), QString(), false);
    }
    for (auto *list : {atomTypes_, bondTypes_}) {
        const int rowHeight = list->fontMetrics().height() + 8;
        for (int row = 0; row < list->count(); ++row) {
            list->item(row)->setSizeHint(QSize(0, rowHeight));
        }
        list->setFixedHeight(list->count() * rowHeight + 2 * list->frameWidth());
    }
}

void MainWindow::refreshBondAnalysis()
{
    view_->refreshConnections();
    refreshSelection();
}

void MainWindow::refreshSelection()
{
    refreshCreation(true);
    ringFamilies_.clear();
    ringFamilySelector_->clear();
    ringIndex_ = 0;
    ringNavigation_->hide();
    const auto &selected = view_->selectedAtom();
    findRing_->setEnabled(selected.has_value());
    if (exploreNeighbors_->isChecked()) {
        if (selected) {
            neighborhood_ = active_->model.neighborhood(*selected, maxBfsDepth, maxBfsAtoms);
            showNeighborhood(neighborhood_.layerEnds.size() > 1 ? 1 : 0);
        } else {
            neighborhood_ = {};
            lessDepth_->setEnabled(false);
            moreDepth_->setEnabled(false);
            layerStatus_->setText(QStringLiteral("请在晶体图或位点表中选择起点。"));
        }
    }
    if (!selected) {
        siteTable_->selectionModel()->clear();
        siteDetails_->setText(active_ ? QStringLiteral("单击晶胞中的原子查看详情。") : QString());
        for (auto *value : shellValues_) {
            value->setText(QStringLiteral("—"));
        }
        return;
    }

    const auto site = selected->site;
    siteTable_->setCurrentCell(static_cast<int>(site), 0);
    const auto shells = active_->model.coordinationShells(*selected, static_cast<int>(shellValues_.size()));
    for (std::size_t shell = 0; shell < shellValues_.size(); ++shell) {
        shellValues_[shell]->setText(QString::number(shells[shell]));
    }
    refreshSiteDetails();
}

void MainWindow::refreshSiteDetails()
{
    const auto site = view_->selectedAtom()->site;
    const auto &atom = active_->model.sites()[site];
    const auto &p = atom.fractional;
    siteDetails_->setText(QStringLiteral("%1（%2）· 配位数 %3\n位点分数坐标（%4, %5, %6）")
        .arg(siteName(atom, static_cast<int>(site)), QString::fromStdString(atom.symbol), shellValues_[0]->text())
        .arg(p[0], 0, 'g', 8).arg(p[1], 0, 'g', 8).arg(p[2], 0, 'g', 8));
}

void MainWindow::populateOrbitEditors()
{
    const auto &model = active_->model;
    const auto &representatives = model.atomTypeRepresentatives();
    std::vector<int> counts(representatives.size());
    for (std::size_t i = 0; i < model.sites().size(); ++i) ++counts[model.atomType(i)];

    auto *list = new QWidget;
    list->setObjectName(QStringLiteral("orbitList"));
    auto *groups = panelLayout(list, 0);
    groups->setSizeConstraint(QLayout::SetMinAndMaxSize);
    orbitEditors_.resize(representatives.size());
    for (std::size_t group = 0; group < representatives.size(); ++group) {
        const auto site = representatives[group];
        const auto basis = model.freeCoordinates(site);
        const auto name = siteName(model.sites()[site], static_cast<int>(site));
        const auto title = QStringLiteral("%1. %2 · %3 位点").arg(group + 1).arg(name).arg(counts[group]);
        auto *header = new QHBoxLayout;
        auto *caption = label(title, "heading");
        caption->setTextFormat(Qt::PlainText);
        caption->setWordWrap(true);
        header->addWidget(caption, 1);
        groups->addLayout(header);
        if (basis.empty()) {
            auto *fixed = paragraph(QStringLiteral("固定位置 · 0 个自由度"));
            fixed->setIndent(12);
            groups->addWidget(fixed);
            continue;
        }

        auto *fields = new QWidget;
        auto *grid = new QGridLayout(fields);
        grid->setContentsMargins(12, 0, 4, 0);
        grid->setVerticalSpacing(4);
        grid->setColumnStretch(0, 1);
        groups->addWidget(fields);
        auto *expand = new QToolButton;
        expand->setProperty("role", "expand");
        expand->setAccessibleName(title);
        expand->setFixedSize(22, 22);
        expand->setCheckable(true);
        expand->setChecked(true);
        expand->setArrowType(Qt::DownArrow);
        header->addWidget(expand);
        connect(expand, &QToolButton::toggled, fields, [expand, fields](bool open) {
            expand->setArrowType(open ? Qt::DownArrow : Qt::RightArrow);
            fields->setVisible(open);
        });
        for (const auto &[axis, direction] : basis) {
            auto &editors = orbitEditors_[group];
            const auto index = editors.size();
            const int row = static_cast<int>(index) * 2;
            const QString axisName(QStringLiteral("xyz").at(axis));
            const auto fieldName = QStringLiteral("%1 · %2").arg(title, axisName);
            const auto hint = QStringLiteral("分数坐标方向 [%1, %2, %3]").arg(direction[0]).arg(direction[1]).arg(direction[2]);
            auto *input = new QDoubleSpinBox;
            input->setAccessibleName(fieldName);
            input->setToolTip(hint);
            input->setDecimals(8);
            input->setRange(0, 1);
            input->setSingleStep(.001);
            input->setKeyboardTracking(false);
            grid->addWidget(new QLabel(axisName), row, 0);
            grid->addWidget(input, row, 1);
            auto *slider = new QSlider(Qt::Horizontal);
            slider->setProperty("role", "coordinate");
            slider->setAccessibleName(fieldName);
            slider->setToolTip(hint);
            slider->setMinimumHeight(22);
            slider->setRange(0, coordinateSteps);
            grid->addWidget(slider, row + 1, 0, 1, 2);
            editors.push_back({axis, slider, input, 0});
            const auto edit = [this, site, group, index](double value) {
                if (!creationMode_->isChecked()) return;
                const auto &editor = orbitEditors_[group][index];
                Coordinates change{};
                change[editor.axis] = value - editor.value;
                if (!view_->selectedAtom() || view_->selectedAtom()->site != site) {
                    view_->selectSite(static_cast<int>(site));
                }
                editCoordinates(change, static_cast<int>(editor.axis), value);
            };
            connect(input, &QDoubleSpinBox::valueChanged, fields, edit);
            connect(slider, &QSlider::valueChanged, fields, [edit](int n) { edit(double(n) / coordinateSteps); });
        }
        syncOrbitEditors(group);
    }
    groups->addStretch();
    orbitScroll_->setWidget(list);
}

void MainWindow::syncOrbitEditors(std::size_t group, int inputAxis, double inputValue)
{
    const auto site = active_->model.atomTypeRepresentatives()[group];
    const auto &position = active_->model.sites()[site].fractional;
    for (auto &editor : orbitEditors_[group]) {
        if (static_cast<int>(editor.axis) == inputAxis) editor.value = inputValue;
        else if (editor.value != 1 || position[editor.axis] != 0) editor.value = position[editor.axis];
        const QSignalBlocker sliderBlock(editor.slider), inputBlock(editor.input);
        editor.slider->setValue(qRound(editor.value * coordinateSteps));
        editor.input->setValue(editor.value);
    }
}

void MainWindow::refreshCreation(bool report)
{
    if (!creationPageActive_) return;
    if (!active_ || !view_->selectedAtom()) {
        orbitLabel_->setText(QStringLiteral("开启创造模式可查看所有原子组的自由坐标。"));
        return;
    }
    const auto &model = active_->model;
    const auto site = view_->selectedAtom()->site;
    const auto &atom = model.sites()[site];
    const auto group = model.atomType(site);
    const auto basis = model.freeCoordinates(site);
    const auto name = siteName(atom, static_cast<int>(site));
    std::size_t members = 0;
    for (std::size_t i = 0; i < model.sites().size(); ++i) {
        if (model.atomType(i) == group) ++members;
    }
    orbitLabel_->setText(QStringLiteral("等效原子组 %1 · %2 个位点\n%3 · %4 个坐标自由度")
        .arg(group + 1).arg(members).arg(name).arg(basis.size()));
    QStringList directions;
    for (const auto &[axis, d] : basis) {
        directions << QStringLiteral("%1 沿 [%2, %3, %4]").arg(QStringLiteral("xyz").at(axis))
            .arg(d[0]).arg(d[1]).arg(d[2]);
    }
    if (report) {
        output_->appendPlainText(QStringLiteral("[%1 · %2] %3 个坐标自由度。%4")
            .arg(structures_->currentText(), name).arg(basis.size())
            .arg(directions.isEmpty() ? QStringLiteral("该位点固定。") :
                 QStringLiteral("分数坐标方向：") + directions.join(QStringLiteral("，"))));
    }
}

void MainWindow::editCoordinates(Coordinates change, int inputAxis, double inputValue)
{
    if (!active_ || !creationMode_->isChecked() || !view_->selectedAtom()) return;
    auto &model = active_->model;
    const auto site = view_->selectedAtom()->site;
    try {
        const auto wrap = model.moveOrbit(site, change);
        view_->refreshEditedOrbit(wrap);
    } catch (const std::domain_error &) {
        syncOrbitEditors(model.atomType(site));
        output_->appendPlainText(QStringLiteral("此坐标会使同组等效位点重合，已保留上一次的位置。"));
        return;
    }
    active_->symmetryCheck.reset();
    saveSymmetry_->hide();
    syncOrbitEditors(model.atomType(site), inputAxis, inputValue);
    for (std::size_t j = 0; j < model.sites().size(); ++j) {
        if (model.atomType(j) != model.atomType(site)) continue;
        for (int axis = 0; axis < 3; ++axis)
            siteTable_->item(static_cast<int>(j), axis+1)->setText(QString::number(model.sites()[j].fractional[axis], 'g', 8));
    }
    refreshSiteDetails();
}

void MainWindow::reportMeasurement(bool complete)
{
    const auto &picks = view_->measurementAtoms();
    const auto &model = active_->model;
    const auto fractional = [&](AtomImage image) {
        auto f = model.sites()[image.site].fractional;
        for (std::size_t i = 0; i < f.size(); ++i) {
            f[i] += image.cell[i];
        }
        return f;
    };
    const auto last = picks.back();
    const auto &s = model.sites()[last.site];
    const auto f = fractional(last);
    output_->appendPlainText(QStringLiteral("[%1] %2 · %3（%4），环境 %5，分数坐标 (%6, %7, %8)")
        .arg(structures_->currentText()).arg(QChar('A' + int(picks.size()) - 1))
        .arg(QString::fromStdString(s.symbol), siteName(s, static_cast<int>(last.site))).arg(model.atomType(last.site) + 1)
        .arg(f[0], 0, 'g', 9).arg(f[1], 0, 'g', 9).arg(f[2], 0, 'g', 9));
    if (!complete) {
        return;
    }
    const auto fromB = [&](AtomImage end) {
        auto delta = fractional(end);
        const auto b = fractional(picks[1]);
        for (std::size_t i = 0; i < b.size(); ++i) {
            delta[i] -= b[i];
        }
        return model.cell().cartesian(delta);
    };
    const auto u = fromB(picks.front());
    if (picks.size() == 2) {
        output_->appendPlainText(QStringLiteral("原子间距 AB = %1 Å").arg(std::hypot(u[0], u[1], u[2]), 0, 'f', 4));
    } else {
        const auto v = fromB(last);
        const double cross = std::hypot(u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]);
        const double dot = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
        output_->appendPlainText(QStringLiteral("夹角 ∠ABC = %1°").arg(std::atan2(cross, dot) * 180 / std::acos(-1.), 0, 'f', 2));
    }
}

void MainWindow::detectShortestRing()
{
    exploreNeighbors_->setChecked(false);
    const auto &selected = view_->selectedAtom();
    if (!selected) {
        return;
    }

    ringFamilies_ = active_->model.shortestRingFamilies(*selected, maxRingSize);
    QString result;
    {
        const QSignalBlocker blocker(ringFamilySelector_);
        ringFamilySelector_->clear();
        std::size_t total = 0;
        for (const auto &family : ringFamilies_) {
            total += family.size();
            const QString entry = QStringLiteral("环族 %1 · %2 个环")
                .arg(ringFamilySelector_->count() + 1).arg(family.size());
            ringFamilySelector_->addItem(entry);
            // Keep the whole report together under the terminal's block limit.
            result += QChar(QChar::LineSeparator);
            result += entry;
        }
        if (ringFamilies_.empty()) {
            result = QStringLiteral("长度 ≤ %1 时未找到环").arg(maxRingSize);
        } else {
            result.prepend(QStringLiteral("%1 元环，共 %2 个，分为 %3 个环族。")
                .arg(ringFamilies_.front().front().size()).arg(total).arg(ringFamilies_.size()));
        }
    }
    output_->appendPlainText(QStringLiteral("[%1 · %2，晶胞 (%3, %4, %5)] 最短环：%6")
        .arg(structures_->currentText(), siteName(active_->model.sites()[selected->site], static_cast<int>(selected->site)))
        .arg(selected->cell[0]).arg(selected->cell[1]).arg(selected->cell[2]).arg(result));
    ringNavigation_->setVisible(!ringFamilies_.empty());
    if (ringFamilies_.empty()) {
        view_->setHighlightedRing({});
    } else {
        showRing(0);
    }
}

void MainWindow::showRing(int index)
{
    const int familyIndex = ringFamilySelector_->currentIndex();
    if (familyIndex < 0) {
        return;
    }
    const auto &family = ringFamilies_.at(familyIndex);
    const int count = static_cast<int>(family.size());
    previousRing_->setEnabled(count > 1);
    nextRing_->setEnabled(count > 1);
    ringIndex_ = (index + count) % count;
    ringPosition_->setText(QStringLiteral("等效环 %1 / %2").arg(ringIndex_ + 1).arg(count));
    view_->setHighlightedRing(family[ringIndex_]);
}

void MainWindow::inspectSpaceGroup()
{
    if (!active_) {
        return;
    }
    try {
        if (!active_->symmetryCheck) {
            active_->symmetryCheck = checkSpaceGroup(active_->model, active_->inputOperations, active_->declaredNumber);
        }
        const auto &result = *active_->symmetryCheck;
        const bool revised = !result.revisedCif.empty();
        const std::array<int, 7> lastNumber{2, 15, 74, 142, 167, 194, 230};
        const QStringList systems{QStringLiteral("三斜"), QStringLiteral("单斜"), QStringLiteral("正交"),
            QStringLiteral("四方"), QStringLiteral("三方"), QStringLiteral("六方"), QStringLiteral("立方")};
        const auto system = std::lower_bound(lastNumber.begin(), lastNumber.end(), result.number) - lastNumber.begin();
        const QString comparison = revised
            ? QStringLiteral("建议修订，可保存含完整对称操作和独立位点的标准晶胞 CIF。")
            : QStringLiteral("与导入结构的空间群操作一致。");
        output_->appendPlainText(QStringLiteral("[%1] 该晶体可能为 %2 空间群（国际编号 %3，%4晶系）。\n"
            "位置容差 %5 Å，标准晶胞中有 %6 个独立位点。%7")
            .arg(structures_->currentText(), QString::fromStdString(result.symbol)).arg(result.number)
            .arg(systems.at(system)).arg(symmetryTolerance).arg(result.independentSites).arg(comparison));
        saveSymmetry_->setVisible(revised);
    } catch (const std::exception &error) {
        output_->appendPlainText(QStringLiteral("[%1] 空间群检查未完成：%2")
            .arg(structures_->currentText(), QString::fromUtf8(error.what())));
    }
}

void MainWindow::saveCif(CifVersion version)
{
    const bool revised = version == CifVersion::RevisedSymmetry;
    if (!active_ || (revised && (!active_->symmetryCheck || active_->symmetryCheck->revisedCif.empty()))) {
        return;
    }
    const QFileInfo source(active_->path);
    QFileDialog dialog(this, revised ? QStringLiteral("保存修订 CIF") : QStringLiteral("另存为 CIF"),
                       source.absolutePath(), QStringLiteral("晶体结构 (*.cif)"));
    dialog.setAcceptMode(QFileDialog::AcceptSave);
    dialog.setDefaultSuffix(QStringLiteral("cif"));
    dialog.selectFile(revised ? source.completeBaseName() + QStringLiteral("_symmetry.cif")
                              : active_->formula + QStringLiteral("_ideal.cif"));
    if (dialog.exec() != QDialog::Accepted) {
        return;
    }
    QSaveFile file(dialog.selectedFiles().first());
    std::string bytes;
    try {
        bytes = revised ? active_->symmetryCheck->revisedCif : exportCif(*active_);
    } catch (const std::exception &error) {
        QMessageBox::warning(this, QStringLiteral("保存失败"),
            QStringLiteral("无法从代表位点还原当前晶胞。\n%1").arg(QString::fromUtf8(error.what())));
        return;
    }
    if (!file.open(QIODevice::WriteOnly) || file.write(bytes.data(), bytes.size()) != static_cast<qint64>(bytes.size())
        || !file.commit()) {
        QMessageBox::warning(this, QStringLiteral("保存失败"), file.errorString());
        return;
    }
    output_->appendPlainText((revised ? QStringLiteral("[%1] 已保存修订 CIF：%2")
                                     : QStringLiteral("[%1] 已另存当前结构：%2")).arg(structures_->currentText(), file.fileName()));
}

void MainWindow::showNeighborhood(int depth)
{
    const auto &ends = neighborhood_.layerEnds;
    if (depth < 0 || static_cast<std::size_t>(depth) >= ends.size()) return;
    depth_ = depth;
    const auto end = ends[depth];
    const auto begin = depth ? ends[depth - 1] : 0;
    std::map<std::string, int> elements;
    for (auto i = begin; i < end; ++i) {
        ++elements[active_->model.sites()[neighborhood_.atoms[i].site].symbol];
    }
    QStringList counts;
    for (const auto &[element, count] : elements)
        counts << QStringLiteral("%1 × %2").arg(QString::fromStdString(element)).arg(count);
    const auto edges = view_->setNeighborhood({neighborhood_.atoms.begin(), neighborhood_.atoms.begin() + end});
    const bool canExpand = static_cast<std::size_t>(depth + 1) < ends.size();
    lessDepth_->setEnabled(depth > 0);
    moreDepth_->setEnabled(canExpand);
    QString status = QStringLiteral("第 %1 层 · 本层 %2 个原子（%3）\n累计 %4 个原子、%5 条键")
        .arg(depth).arg(end - begin).arg(counts.join(QStringLiteral("，"))).arg(end).arg(edges);
    if (!canExpand) {
        if (neighborhood_.atomLimitReached)
            status += QStringLiteral("\n下一整层超出 %1 个原子的显示上限。").arg(maxBfsAtoms);
        else if (depth == maxBfsDepth)
            status += QStringLiteral("\n已达层数上限。");
        else
            status += QStringLiteral("\n已遍历整个分量。");
    }
    layerStatus_->setText(status);
    const auto &root = neighborhood_.atoms.front();
    output_->appendPlainText(QStringLiteral("[%1] BFS · %2 [%3, %4, %5] · %6")
        .arg(structures_->currentText(), siteName(active_->model.sites()[root.site], static_cast<int>(root.site)))
        .arg(root.cell[0]).arg(root.cell[1]).arg(root.cell[2]).arg(status.replace('\n', QStringLiteral(" · "))));
}

void MainWindow::detectPeriodicComponents()
{
    exploreNeighbors_->setChecked(false);
    const auto components = active_->model.periodicComponents();
    const std::array<QString, 4> dimensions{QStringLiteral("离散基团"), QStringLiteral("链"),
                                            QStringLiteral("层"), QStringLiteral("三维骨架")};
    QString result = QStringLiteral("[%1] 连通分量检测：%2 类（按晶胞平移归并）")
        .arg(structures_->currentText()).arg(components.size());
    for (std::size_t index = 0; index < components.size(); ++index) {
        const auto &component = components[index];
        result += QChar(QChar::LineSeparator);
        result += QStringLiteral("  分量 %1：%2（%3D，%4 个代表位点） · %5 %6")
            .arg(index + 1).arg(dimensions[component.dimension])
            .arg(component.dimension).arg(component.siteCount)
            .arg(component.dimension == 0 ? QStringLiteral("完整组成") : QStringLiteral("最简式"),
                 QString::fromStdString(component.formula));
    }
    output_->appendPlainText(result);
}
