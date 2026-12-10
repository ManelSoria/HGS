function [Cv] = HGScv(Cp)
% Calculate molar heat capacity at constant volume.
%
% :param Cp: Molar heat capacity at constant pressure (kJ/(mol K)).
%
% :returns: Molar heat capacity (kJ/(mol K)).

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

global R; HGSr

Cv = Cp - R;  

end