mdl = EulerBernoulliModel();

% === Small-deflection ===
% principal cosine direction: B ∥ [cos β_R, sin β_R]
alpha_cos = mdl.beta_R_degree;          % ≈ 45°
alpha_sin = mdl.beta_R_degree + 90;     % ≈ 135°

[ xCsm, yCsm, thCsm ] = mdl.solve_small(alpha_cos, 5);   % cos-like
[ xSsm, ySsm, thSsm ] = mdl.solve_small(alpha_sin, 5);   % sin-like

% === Large-deflection C and V ===
[ xC, yC, thC ] = mdl.solve_large(20, 'C');   % B antiparallel to principal
[ xV, yV, thV ] = mdl.solve_large(20, 'V');   % B parallel to principal

% === Small-deflection: Sine shape animation ===
%mdl.animation_sine() % Uncomment to see