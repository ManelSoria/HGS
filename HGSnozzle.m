function  [species,n,T,v,M,A,F,Isp] = HGSnozzle(species,n0,T0,P0,P,Pa,Fro_Shift)
% Evaluate an isentropic nozzle expansion at each requested outlet pressure.
%
% :param species: Species names or one-based database indices in composition order.
% :param n0: Inlet molar flow rate of each species (mol/s).
% :param T0: Inlet temperature (K).
% :param P0: Absolute inlet pressure (bar).
% :param P: Vector of absolute outlet pressures (bar).
% :param Pa: Absolute ambient pressure (bar).
% :param Fro_Shift: Composition model, 'Frozen' or 'Shifting' (local equilibrium).
%
% :returns: Species, molar flow rates (mol/s, species by pressure), temperature (K),
%     velocity (m/s), Mach number, area (m²), thrust (N) and velocity divided by
%     standard gravity (s), in that order.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

global HGSdata; HGSload
[id] = HGSid(species);

% Rebuild mixtures so that the rows of n match the returned species.
if max(id) > length(HGSdata.Mm)
   [species,n0] = HGSrebuild(species,n0);
   [id] = HGSid(species);
end

% Total mass
[S,mm,H] = HGSprop(id,n0,T0,P0,'S','Mm','H');
inlet = [S,mm,H];
m=sum(n0)*mm*1e-3; % kg/s
g0 = 9.807;

% A misspelled composition model must not fall back to either one.
if ~strcmpi(Fro_Shift,'Shifting') && ~strcmpi(Fro_Shift,'Frozen')
    error('HGSnozzle: Fro_Shift <%s> not understood; use Shifting or Frozen',Fro_Shift);
end

% Preallocate
np = numel(P);
T = zeros(1,np); n = zeros(numel(id),np); M = zeros(1,np); v = zeros(1,np);
A = zeros(1,np); F = zeros(1,np); Isp = zeros(1,np);

for ii=1:length(P)
    fprintf('P = %f,  %i /%i \n',P(ii),ii,length(P))
    [T(ii),~,n(:,ii),M(ii),flag,v(ii)] = HGSisentropic(id,n0,T0,P0,Fro_Shift,'P',P(ii),[],[],inlet); % K , mols, [],...
    if flag ~=1, error('HGSnozzle failed to converge/1 flag=%d',flag), end  
    Rg = HGSprop(id,n(:,ii),T(ii),P(ii),'Rg'); % kJ/(kg*K)
    rho = P(ii)*1e5/(Rg*1000*T(ii)); % kg/m^3 Convert bar to Pa g 2 kG
    A(ii) = m/(v(ii)*rho); % m^2
    F(ii) = m*v(ii)+A(ii)*(P(ii)-Pa)*1e5; % Convert bar to Pa
    Isp(ii) = v(ii)/g0;
end


end