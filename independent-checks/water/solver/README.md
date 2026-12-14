# TNET3 water comparison

This directory is a standalone adaptation of the original V50_CPP v1.0 water core and five-probe benchmark. The driver's `comp` option is the fixed-property, hydraulic-head specialization of compensated iMOC in Koo (2022), Eq. (12). The comparator and PRC use the same EPANET translation, initial data, pressure-dependent demands, pump curves, resistance valves, head and flow conventions, hydraulic time and numerical tolerances. This driver is for the supplied single-phase TNET3 case with fixed Darcy factors.

## Characteristic equations

For a reach from L to R, let C denote local CFL, Y = g A / a, b = Y / C, k = (1+C⁻²)/2, l = (1−C⁻²)/2 and h = Δt/(2C²). The signed source S(Q) = f Q |Q|/(2 D A) uses an initial Darcy factor inferred on import. A prime denotes the next time level. The two compensated equations are

    k Q'R − l Q'L + b H'R + h S(Q'R) = k QL − l QR + b HL − h S(QL)
    k Q'L − l Q'R − b H'L + h S(Q'L) = k QR − l QL − b HR − h S(QR)

Adding the two equations arriving at an interior point eliminates its head. For a pipe, the flow Jacobian has off-diagonal entries −l, diagonal k + h S' at each end and 2(k + h S') inside. Since k > |l| and S' ≥ 0, this block is positive definite. Each Newton iteration uses one tridiagonal factorization and three right-hand sides to express the flow update as a particular correction and two endpoint head responses. The code condenses these contributions into the same junction and device equations as PRC. After convergence, subtracting the two arriving equations recovers the internal head. At local C = 1 everywhere, both methods reduce to the same aligned characteristics.

PRC retains its original pressure tridiagonal and scalar Darcy inversions. A fixed tridiagonal factorization and endpoint responses can be reused whenever the coefficients repeat. The common quadratic inverse uses the cancellation-safe expression 2r/(1+sqrt(1+4d|r|)) for Q + d Q |Q| = r. Evaluating the mean right-hand side of the two coincident characteristics at an interior point needs one inversion. Both characteristic residuals are checked.

Both codes retain the structural zeros on the fixed TNET3 network, reuse symbolic sparse LU analysis and refactor the current Jacobian. They share an analytic device Jacobian, backtracking Newton, an uncondensed residual check and post-solve checks of both characteristics and junction balance. The three right-hand sides in compensated iMOC are recomputed because friction changes its tridiagonal Jacobian. The two methods share the driver, compiler flags and timing scope. Import, output and postprocessing are excluded. Native head retention at the same five probes and the full grid pressure scan are included.

## Reproduction

With the dependencies from the surrounding comparison directory, run

    EIGEN_DIR="$PWD/../deps" sh build.sh
    python3 control_water.py

Alternatively use EIGEN_DIR for the root containing Eigen/ and V50_EPANET_LIBRARY for a local EPANET 2.2 library. On Linux use V50_EPANET_LIBRARY to specify the shared library. Rebuild from a clean copy when changing headers, compilers or flags. Use the enclosing run.py for the timing study. The optional WATER_DUMP=1 environment variable exports extra audit files outside the timed region.

The independent Python check reconstructs the signed residuals from successive state snapshots for 5,014 characteristic equations at each of two steps during the valve ramps (maximum CFL 2 and 16). It also compares five probe histories and all final heads and flows after 500 aligned steps on 9,860 reaches for the 0.5-s ramp. The separate local verification log accompanies the code. No timings enter this check. The timing file inherits columns for other integration methods from the common driver. Inactive diagnostic columns are placeholders. Use max_node_residual_m3s and max_characteristic_residual_m3s for the two methods in this comparison.
