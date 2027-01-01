// Optional parts of the program, which the user can switch on in the
// Extensions menu. An extension is a tab next to the graphs.
//
// To add one: derive from Extension, and add it to the list in
// src/extensions/extensions.cpp.
#pragma once

#include <QString>
#include <QWidget>

#include <functional>
#include <vector>

#include "gamma.h"
#include "scenario.h"

// What an extension gets to see. Nothing in it may be changed.
struct ExtensionData {
    const Result* result = nullptr;     // nullptr if there is no simulation
    const GammaTable* gammas = nullptr;
    const MaterialTable* materials = nullptr;
    Geometry geometry;
};

class Extension : public QWidget {
    Q_OBJECT

public:
    using QWidget::QWidget;

    // A new simulation, or none. The data stays valid until the next call.
    virtual void setData(const ExtensionData& data) = 0;

    // The user moved to another sample of the simulation.
    virtual void setMoment(int index) = 0;
};

struct ExtensionInfo {
    QString id;             // for the settings; never translate or change it
    QString title;
    QString description;
    std::function<Extension*()> create;
};

std::vector<ExtensionInfo> availableExtensions();
