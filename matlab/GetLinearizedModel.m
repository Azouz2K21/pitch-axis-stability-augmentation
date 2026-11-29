clear
clc
close all

X_dot0 = zeros(9,1);

% State order must match StabilityAxesModel:
% [VT; alpha; theta; Q; beta; phi; P; R; psi]
VT0 = 85;
alpha0 = 0;
theta0 = 0.1;
Q0 = 0;
beta0 = 0;
phi0 = 0;
P0 = 0;
R0 = 0;
psi0 = 0;
X0 = [VT0; alpha0; theta0; Q0; beta0; phi0; P0; R0; psi0];

% Input order must match StabilityAxesModel:
% [deltaT1; deltaT2; deltaA; deltaE; deltaR]
deltaT10 = 0.08;
deltaT20 = 0.08;
deltaA0 = 0;
deltaE0 = -0.1;
deltaR0 = 0;
U0 = [deltaT10; deltaT20; deltaA0; deltaE0; deltaR0];

perturbationSize = 10e-5;
dx_dot = perturbationSize * ones(9,9);
dx = perturbationSize* ones(9,9);
du = perturbationSize * ones(9,9);

[E,A_implicit,B_implicit] = Linearize(@ImplicitStabilityAxesModel, X_dot0, X0, U0, dx_dot, dx, du);

A = -inv(E) * A_implicit;
B = -inv(E) * B_implicit;

% Longitudinal subsystem: states [VT; alpha; theta; Q]
A_long = A(1:4,1:4);
B_long = B(1:4,[1 2 4]);   % throttle 1, throttle 2, elevator
