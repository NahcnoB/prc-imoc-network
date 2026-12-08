Yow-type inertial-multiplier iMOC network comparison

The implemented equations are the conventional iMOC characteristics in Koo (2022), Eq. (12), specialized to fixed composition and ideal-isothermal constant properties. This is a new network implementation, not Yow's original program or the full real-gas software used in 2022.

For each reach, alpha=c*dt/dx, K=(1+1/alpha^2)/2, L=(1-1/alpha^2)/2, B=A/(c*alpha), h=dt/(2*alpha^2):
 C+ at R: K M_R' - L M_L' + B p_R' - K M_L + L M_R - B p_L + h(S_L+S_R') = 0.
 C- at L: K M_L' - L M_R' - B p_L' - K M_R + L M_L + B p_R + h(S_R+S_L') = 0.
 S=f*c^2*M*abs(M)/(2*D*A*p).

Pressure and mass flow are solved together by sparse Newton with analytical Jacobians. Junction pressures, signed mass balances, and prescribed-ratio compressor equations follow the shared physical model. The unchanged PRC constructor supplies input validation and the common initial fields; it supplies no Yow time step. The full sparse solve is an implementation choice, not proof of the best possible cost of this method.

The physical-mass identity for a pipe with uniform alpha is:
 delta_mass - dt*(F_old+F_new)/2 + dt^2*delta(S_R-S_L)/(4*alpha^2) = 0.
It remains valid for each shortened step. The diagnostic is not backward-Euler native conservation. PRC rows use NaN for the Yow-specific identity field. The common observer computes trapezoidal inventory/flux consistency for both methods.

Tests: randomized positive-pressure Jacobians including reverse flow; exact centered-box Fourier factor for source-free periodic waves; equivalence with PRC for source-free periodic and synthetic eight-node network waves; CFL-one frictional periodic equivalence; source-bearing pipe mass identity. Network tests retain the public topology but deliberately use compatible low-amplitude source-free initial/boundary data. Failed exploratory checks in verification_*_v2 are retained: directly removing friction from the field initial state exceeded the declared low-Mach bound. They do not represent failures of the final synthetic verification tests.

Run ./build.sh; runner --case INPUT --output NEW_DIR --method yow|prc|moc --dt SECONDS --duration 86400. The common 60-s output sampler is designed for the 24-h study. --tolerance-scale multiplies both methods' absolute and relative nonlinear tolerances (default 1). --verify runs independent checks.

No submitted manuscript, production PRC source, archived FDM results, or prior numerical campaign is changed.
