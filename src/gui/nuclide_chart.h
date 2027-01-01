// The map of all nuclides: neutrons to the right, protons up.
#pragma once

#include <QDialog>
#include <QPointF>
#include <QWidget>

#include "nuclide.h"

class QLabel;
class QPushButton;

class ChartView : public QWidget {
    Q_OBJECT

public:
    explicit ChartView(const NuclideTable& table, QWidget* parent = nullptr);

    void setSelected(const Nuclide* nuclide);
    const Nuclide* selected() const { return selected_; }
    const Nuclide* nuclideAt(const QPointF& position) const;
    void zoom(double factor, const QPointF& fixed);

    QSize sizeHint() const override { return {900, 600}; }

signals:
    void hovered(const Nuclide* nuclide);   // nullptr if there is none
    void clicked(const Nuclide* nuclide);
    void doubleClicked(const Nuclide* nuclide);

protected:
    void paintEvent(QPaintEvent* event) override;
    void wheelEvent(QWheelEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;
    void resizeEvent(QResizeEvent* event) override;

private:
    QRectF cellOf(const Nuclide& nuclide) const;
    void fitAll();

    const NuclideTable& table_;
    const Nuclide* selected_ = nullptr;
    double cell_ = 5.0;         // pixels per nucleon
    QPointF origin_;            // where N = 0, Z = 0 is
    bool fitted_ = true;        // still showing everything
    QPointF pressed_;
    QPointF last_;
    bool dragging_ = false;
};

class NuclideChart : public QDialog {
    Q_OBJECT

public:
    explicit NuclideChart(const NuclideTable& table, QWidget* parent = nullptr);
    ChartView* view() const { return view_; }

signals:
    void chosen(const QString& name);   // add this one to the sample

private:
    void showFacts(const Nuclide* nuclide);

    ChartView* view_ = nullptr;
    QLabel* facts_ = nullptr;
    QPushButton* add_ = nullptr;
};
