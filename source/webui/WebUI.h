#pragma once
#include "../Parameters.h"

class WebUI {
public:
    explicit WebUI(Parameters& P);
    void run();
private:
    Parameters& P;
};
