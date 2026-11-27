#include "LiveDiagnostics.hpp"
#include <cstdio>

namespace {
// CTest reads through a pipe. Deliver printf and synchronized iostream output
// as it is produced, including the short tests with no time integration.
struct LiveOutput {
    LiveOutput() {
        if (grmhd_test::liveDiagnostics()) std::setvbuf(stdout,nullptr,_IONBF,0);
    }
} liveOutput;
}
