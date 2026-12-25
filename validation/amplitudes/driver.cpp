#include "CPPProcess.h"
#include <iostream>
#include <iomanip>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    CPPProcess process;
    process.initProc(argv[1]);
    if ((process.nexternal != 4 && process.nexternal != 3) || process.nprocesses != 1) return 2;
    double data[CPPProcess::nexternal][4];
    std::vector<double*> momenta;
    for (auto &row : data) {
        for (auto &component : row)
            if (!(std::cin >> component)) return 3;
        momenta.push_back(row);
    }
    process.setMomenta(momenta);
    process.sigmaKin();
    std::cout << "QFTGEN_RESULT " << std::scientific << std::setprecision(17)
              << process.getMatrixElements()[0] << std::endl;
}
