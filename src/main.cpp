#include "mainwindow.h"

#include <QApplication>

int main(int argc, char *argv[])
{
    QApplication app(argc, argv);
    app.setOrganizationName(QStringLiteral("Crystalithm"));
    app.setApplicationName(QStringLiteral("Crystalithm"));
    app.setApplicationDisplayName(QStringLiteral("Crystalism"));
    MainWindow window;
    window.show();
    return app.exec();
}
