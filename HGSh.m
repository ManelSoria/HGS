function [H] = HGSh(a,T)
% Calculate molar enthalpy.
%
% :param a: NASA polynomial coefficients for the applicable temperature interval.
% :param T: Temperature (K).
%
% :returns: Molar enthalpy (kJ/mol).

% By Caleb Fuster, Manel Soria and Arnau Miró

global R; HGSr

H = R * (a(6) + sum(a(1:5).*(T.^(1:5))./(1:5))); % [kJ/mol]

end