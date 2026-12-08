function [Cp] = HGScp(a,T)
% Calculate molar heat capacity at constant pressure.
%
% :param a: NASA polynomial coefficients for the applicable temperature interval.
% :param T: Temperature (K).
%
% :returns: Molar heat capacity (kJ/(mol K)).

% By Caleb Fuster, Manel Soria and Arnau Miró

global R; HGSr;

Cp = R * (a(1) + sum(a(2:5).*(T.^(1:4)))); % [kJ/mol*K]


end