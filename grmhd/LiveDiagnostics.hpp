#pragma once
#include <cstdlib>

namespace grmhd_test {
// The dashboard sets this in the test process only.
inline bool liveDiagnostics() {
#ifdef _MSC_VER
    static const bool enabled=[] {
        size_t size=0;
        return getenv_s(&size,nullptr,0,"BHSIM_LIVE")==0 && size>1;
    }();
#else
    static const bool enabled=std::getenv("BHSIM_LIVE")!=nullptr;
#endif
    return enabled;
}
}
