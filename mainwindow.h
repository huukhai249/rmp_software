#ifndef MAINWINDOW_H
#define MAINWINDOW_H

#include <QMainWindow>
#include <QTreeWidget>

class QTreeWidget;
class QTextEdit;

class MainWindow : public QMainWindow
{
    Q_OBJECT

public:
    MainWindow(QWidget *parent = nullptr);

private:
    void createMenu();
    void createToolBar();
    void createDockPanels();
    void createCentralWidget();
    void showGeometryWorkspace();
    void createGeometryToolbar();
    void createVTKWidget();

    QTreeWidget *modelTree;
    QTextEdit *logOutput;
 public slots:
    void onModelTreeItemClicked(QTreeWidgetItem *item, int column);
};

#endif
