function [S] = HGSs(a,T,P,state)
% Calculate molar entropy including the gas pressure correction.
%
% :param a: NASA polynomial coefficients for the applicable temperature interval, one species per row.
% :param T: Temperature (K).
% :param P: Absolute pressure (bar), one value or one per species. Zero skips the
%     pressure correction.
% :param state: Database phase code, or a cell array with one code per species. 'G'
%     selects the ideal gas pressure correction.
%
% :returns: Molar entropy (kJ/(mol K)), one value per species.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

if iscolumn(a)
    a = a.'; % A coefficient vector represents one species.
end
if ischar(state)
    state = {state};
end

global R; HGSr

Pref = 1; % [bar]

S = R * (a(:,7) + a(:,1)*log(T) + a(:,2:5)*((T.^(1:4))./(1:4)).'); % [kJ/mol*K]

% Only gases at a nonzero pressure get the pressure correction.
P   = P(:).*ones(size(S));
gas = strcmp(state(:),'G') & P ~= 0;
S(gas) = S(gas) - R*log(P(gas)/Pref);

end