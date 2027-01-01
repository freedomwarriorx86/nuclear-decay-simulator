// The decay chain as a plain technical drawing: lighter nuclei to the right,
// more protons higher up. Alpha decays run down to the right, beta decays
// straight up. The rulers show the mass number and the proton number.
#pragma once

#include <QRectF>
#include <QString>
#include <QStringList>
#include <QWidget>

#include <vector>

#include "decay_chain.h"

class ChainView : public QWidget {
    Q_OBJECT

public:
    explicit ChainView(QWidget* parent = nullptr);

    // The chain must stay alive until the next call. nullptr clears the view.
    void setChain(const DecayChain* chain);

    // Activity of every member at the moment shown, in becquerel.
    void setActivities(std::vector<double> activities);
    void setRareVisible(bool on);
    void setSelected(const QString& name);

    // Plain text in the corners: the sample, what it does at this moment, and
    // anything the user should know about.
    void setSampleText(const QStringList& lines);
    void setMomentText(const QStringList& lines);
    void setWarning(const QString& text);

    QSize sizeHint() const override { return {700, 380}; }
    QSize minimumSizeHint() const override { return {360, 180}; }

signals:
    void memberClicked(const QString& name);    // empty if none was hit

protected:
    void paintEvent(QPaintEvent* event) override;
    void resizeEvent(QResizeEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    bool event(QEvent* event) override;

private:
    void layOut();
    int memberAt(const QPointF& position) const;    // -1 if none
    QString describe(std::size_t index) const;
    void drawRulers(QPainter& painter) const;
    void drawTexts(QPainter& painter) const;
    void drawLinks(QPainter& painter) const;
    void drawMember(QPainter& painter, std::size_t index) const;

    const DecayChain* chain_ = nullptr;
    std::vector<double> reach_;
    std::vector<double> activities_;
    std::vector<QRectF> boxes_;     // empty rectangle if hidden

    struct Tick {
        double position;
        QString label;
    };
    std::vector<Tick> massTicks_;
    std::vector<Tick> chargeTicks_;

    QStringList sampleText_;
    QStringList momentText_;
    QString warning_;
    bool rareVisible_ = false;
    int hidden_ = 0;
    QString selected_;
};
