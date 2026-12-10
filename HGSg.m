function [G] = HGSg(S,H,T)
% Calculate molar Gibbs energy as H minus T times S.
%
% :param S: Molar entropy (kJ/(mol K)).
% :param H: Molar enthalpy (kJ/mol).
% :param T: Temperature (K).
%
% :returns: Molar Gibbs energy (kJ/mol).

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

G = H - T*S; % [kJ/mol]

end