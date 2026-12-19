#include "mainwindow.h"

#include <QApplication>
#include <QIcon>

int main(int argc, char *argv[])
{
    QApplication app(argc, argv);
    app.setOrganizationName(QStringLiteral("Crystalithm"));
    app.setApplicationName(QStringLiteral("Crystalithm"));
    app.setApplicationDisplayName(app.applicationName());
    app.setWindowIcon(QIcon(QStringLiteral(":/icons/Crystalithm.png")));
    MainWindow window;
    window.show();
    // Explorer supplies absolute paths. Qt preserves Unicode and quoted spaces.
    const auto paths = app.arguments().mid(1);
    for (const auto &path : paths) {
        if (path.endsWith(QStringLiteral(".cif"), Qt::CaseInsensitive))
            window.importFile(path);
    }
    return app.exec();
}
