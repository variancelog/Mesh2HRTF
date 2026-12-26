// EUPL-1.2. Test-only hooks in a temporary copy of NC_IterativeSolverCGS.
// Record full precision row products before the formatted field writers run.
std::ofstream products("products.bin", std::ios::binary | std::ios::app);
auto record = [&](Vector<Complex>& v) {
    for (int row=0; row<numRowsOfCoefficientMatrix_; ++row) {
        const double pair[] = {v[row].re(), v[row].im()};
        products.write(reinterpret_cast<const char*>(pair), sizeof(pair));
    }
    if (!products) std::abort();
};
auto explicit_residual = [&]() {
    // The operator includes the right preconditioner. zrhs is still the
    // original RHS here, and zX_j is the candidate in Krylov coordinates.
    NC_MatrixVectorMultiplication(zX_j, zV_j, workspace);
    record(zX_j);
    record(zV_j);
    double residual = 0., rhs = 0.;
    for (int row=0; row<numRowsOfCoefficientMatrix_; ++row) {
        residual += (zrhs[row] - zV_j[row]).qnorm();
        rhs += zrhs[row].qnorm();
    }
    std::ofstream stats("residuals.txt", std::ios::app);
    stats << std::setprecision(17) << std::sqrt(residual / rhs) << '\n';
    if (!stats) std::abort();
};
