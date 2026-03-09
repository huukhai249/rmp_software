#include "mainwindow.h"

#include <QMenuBar>
#include <QToolBar>
#include <QStatusBar>
#include <QDockWidget>
#include <QTreeWidget>
#include <QTextEdit>
#include <QVBoxLayout>
#include <QAction>

MainWindow::MainWindow(QWidget *parent)
    : QMainWindow(parent)
{
    resize(1300, 800);
    setWindowTitle("RMP Lab Simulation Software");

    createMenu();
    createToolBar();
    createDockPanels();
    createCentralWidget();

    statusBar()->showMessage("Ready");


    connect(modelTree, &QTreeWidget::itemClicked, this, &MainWindow::onModelTreeItemClicked);

}

void MainWindow::createMenu()
{
    QMenu *fileMenu = menuBar()->addMenu("File");
    fileMenu->addAction("New");
    fileMenu->addAction("Open");
    fileMenu->addAction("Save");
    fileMenu->addSeparator();
    fileMenu->addAction("Exit", this, &QWidget::close);

    QMenu *runMenu = menuBar()->addMenu("Run");
    runMenu->addAction("Run Simulation");
}

void MainWindow::createToolBar()
{
    QToolBar *toolbar = addToolBar("Main Toolbar");
    toolbar->addAction("Mesh");
    toolbar->addAction("Solve");
    toolbar->addAction("Post");
}

void MainWindow::createDockPanels()
{
    // Model Tree
    QDockWidget *treeDock = new QDockWidget("Model", this);
    modelTree = new QTreeWidget();
    modelTree->setHeaderLabel("Project Structure");

    modelTree->addTopLevelItem(new QTreeWidgetItem(QStringList() << "Geometry"));
    modelTree->addTopLevelItem(new QTreeWidgetItem(QStringList() << "Mesh"));
    modelTree->addTopLevelItem(new QTreeWidgetItem(QStringList() << "Physics"));
    modelTree->addTopLevelItem(new QTreeWidgetItem(QStringList() << "Solver"));
    modelTree->addTopLevelItem(new QTreeWidgetItem(QStringList() << "Results"));

    treeDock->setWidget(modelTree);
    addDockWidget(Qt::LeftDockWidgetArea, treeDock);

    // Log Output
    QDockWidget *logDock = new QDockWidget("Console", this);
    logOutput = new QTextEdit();
    logOutput->setReadOnly(true);
    logDock->setWidget(logOutput);
    addDockWidget(Qt::BottomDockWidgetArea, logDock);
}

void MainWindow::createCentralWidget()
{
    QTextEdit *visualization = new QTextEdit();
    visualization->setText("Visualization Area\n(Replace with VTK later)");
    visualization->setReadOnly(true);

    setCentralWidget(visualization);
}

void MainWindow::onModelTreeItemClicked(QTreeWidgetItem *item, int column)
{
    if(item->text(0) == "Geometry")
    {
        // showGeometryWorkspace();
        logOutput->append("On click on geometry");
    }
}

void MainWindow::showGeometryWorkspace()
{
    createGeometryToolbar();
    createVTKWidget();
}

void MainWindow::createGeometryToolbar()
{

}

void MainWindow::createVTKWidget()
{

}
