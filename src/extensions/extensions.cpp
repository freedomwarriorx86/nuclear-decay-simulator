// The list of optional parts. CMake decides which ones are built in.
#include "extension.h"

#ifdef OPENDECAY_DETECTOR
#include "detector/detector_view.h"
#endif

std::vector<ExtensionInfo> availableExtensions() {

    std::vector<ExtensionInfo> list;

#ifdef OPENDECAY_DETECTOR
    list.push_back({"detector", QObject::tr("Detector"),
                    QObject::tr("A Geiger counter and a gamma spectrum"),
                    [] { return new DetectorView; }});
#endif

    return list;
}
