// A line graph over time, with a cursor that shows the values at one moment.
#pragma once

#include <QColor>
#include <QString>
#include <QWidget>

#include <functional>
#include <vector>

struct PlotSeries {
    QString name;
    QColor color;
    std::vector<double> average;    // drawn as a solid line
    std::vector<double> run;        // the random run, drawn faintly
};

class PlotView : public QWidget {
    Q_OBJECT

public:
    using Formatter = std::function<QString(double)>;

    PlotView(const QString& title, Formatter formatter,
             QWidget* parent = nullptr);

    // Times are in seconds.
    void setData(const std::vector<double>& times, bool logarithmicTime,
                 std::vector<PlotSeries> series);
    void setLogarithmicValues(bool on);
    void setRunVisible(bool on);
    void setCursor(int index);
    void setHighlighted(const QString& name);   // empty for none

    QSize sizeHint() const override { return {700, 300}; }
    QSize minimumSizeHint() const override { return {360, 170}; }

signals:
    void cursorMoved(int index);

protected:
    void paintEvent(QPaintEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;

private:
    QRectF plotArea() const;
    double xOf(double time) const;
    double yOf(double value) const;
    void updateRange();
    void drawAxes(QPainter& painter) const;
    void drawLine(QPainter& painter, const std::vector<double>& values) const;
    void drawLegend(QPainter& painter) const;
    void moveCursorTo(double x);

    QString title_;
    Formatter formatter_;
    std::vector<double> times_;
    std::vector<PlotSeries> series_;
    std::vector<std::size_t> visible_;  // series big enough to see
    bool logTime_ = false;
    bool logValues_ = false;
    bool runVisible_ = true;
    int cursor_ = 0;
    QString highlighted_;
    double low_ = 0.0;
    double high_ = 1.0;
};
