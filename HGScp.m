function [Cp] = HGScp(a,T)
% Calculate molar heat capacity at constant pressure.
%
% :param a: NASA polynomial coefficients for the applicable temperature interval, one species per row.
% :param T: Temperature (K).
%
% :returns: Molar heat capacity (kJ/(mol K)).

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

if iscolumn(a)
    a = a.'; % A coefficient vector represents one species.
end

global R; HGSr;

Cp = R * (a(:,1) + a(:,2:5)*(T.^(1:4)).'); % [kJ/mol*K]


end