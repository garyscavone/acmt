function [A, B, C, D] = tmmCylCone( r1, r2, L, Gamma, Zc )
% TMMCYLCONE:  Compute the transfer-matrix coefficients for a cylindrical
% or conical section.
%
% [A B C D] = TMMCYLCONE( R1, R2, L, GAMMA, ZC ) returns the coefficients
% of the transfer matrix describing a 1D cylindrical or conical waveguide
% section. R1 is the section input radius and R2 is the section output
% radius. L is the section length (along the principal axis for plane waves
% or along the wall for conical sections when using a spherical-wave
% calculation. GAMMA is a 1D vector of wave propagation values (wave
% numbers, with or without losses) at which the coefficients are computed,
% and ZC is the characteristic impedance of the section. For a cylindrical
% section, R1 and R2 should be the same values. The returned values are
% vectors of the same dimension as GAMMA.
%
% by Gary P. Scavone, McGill University, 2013-2026, with updates
% provided by Champ Darabundit and Miranda Jackson, 2023-2024.

if nargin ~= 5
  error( 'Invalid number of arguments.');
end
if ~isvector(Gamma)
  error( 'Gamma should be a 1D vector.' );
end

beta = (r2 - r1)/(r1 * L); % 1 / x1

sinhL = sinh( L * Gamma );
coshL = cosh( L * Gamma );
A = r2*coshL/r1 - beta*sinhL./Gamma;
B = r1 * Zc .* sinhL / r2;
C = ((r2/r1 - beta^2./Gamma.^2).*sinhL + ...
  L * beta^2*coshL./Gamma)./Zc;
D = r1*(coshL + beta*sinhL./Gamma)/r2;
