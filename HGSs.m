function [S] = HGSs(a,T,P,state)
% Calculate molar entropy including the gas pressure correction.
%
% :param a: NASA polynomial coefficients for the applicable temperature interval.
% :param T: Temperature (K).
% :param P: Absolute pressure (bar).
% :param state: Database phase code. 'G' selects the ideal gas pressure correction.
%
% :returns: Molar entropy (kJ/(mol K)).

% By Caleb Fuster, Manel Soria and Arnau Miró

global R; HGSr

Pref = 1; % [bar]

S = R * (a(7) + a(1)*log(T) + sum(a(2:5).*(T.^(1:4))./(1:4))); % [kJ/mol*K]

if strcmp('G',state) &&  P ~= 0
    S = S-R*log(P/Pref); 
end

end