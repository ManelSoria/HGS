function [H] = HGSh(a,T)
% Calculate molar enthalpy.
%
% :param a: NASA polynomial coefficients for the applicable temperature interval, one species per row.
% :param T: Temperature (K).
%
% :returns: Molar enthalpy (kJ/mol).

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

if iscolumn(a)
    a = a.'; % A coefficient vector represents one species.
end

global R; HGSr

H = R * (a(:,6) + a(:,1:5)*((T.^(1:5))./(1:5)).'); % [kJ/mol]

end