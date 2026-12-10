function [species,n,Gmin] = HGSeq(species,n0,T,P,options)
% Minimise Gibbs energy at fixed temperature and pressure while conserving each element.
%
% :param species: Species names or one-based database indices in composition order.
% :param n0: Initial amount of each species (mol). Include candidate products at
%     zero mol.
% :param T: Temperature (K).
% :param P: Absolute pressure (bar).
% :param options: Optional fmincon options. Defaults to the interior-point algorithm
%     with TolX = 1e-8.
%
% :returns: Species, equilibrium amounts (mol) and minimum total Gibbs energy (kJ).

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

%% Checks
spec = length(species);

if length(n0) ~= spec
    error('Ups..., Species and mols have not the same length. Check it')
end

if length(T) ~= 1
    error('Ups..., Temperatures length has multiple options. Check it')
end


global HGSdata; HGSload
[id] = HGSid(species);

% Rebuild mixtures
if max(id) > length(HGSdata.Mm)
   [species,n0] = HGSrebuild(species,n0);
   [id] = HGSid(species);
end


%% Options
if ~exist('options','var') || isempty(options)
    options = optimset('Algorithm','interior-point','Display','off','TolX',1e-8);
end


%% Setting fmincon parameters
% [n,Gmin,exitflag] = fmincon(fun,x0,A,b,Aeq,beq,lb,ub,nonlcon,options)

% Function: fun. 
global R; HGSr
% The mixing term below applies only to gas species.
if ~all(strcmp(HGSdata.state(id),'G'))
    error('Ups,.. Right now entropy can be calculated only for gas mixtures')
end
H  = zeros(numel(id),1);
S0 = zeros(numel(id),1);
for ii=1:numel(id)
    [H(ii),S0(ii)] = HGSprop(id(ii),1,T,1,'H','S');
end
minG = @(n) mixtureGibbs(n,H,S0,T,P,R);

% Parameters
[A,b,Aeq,beq,lb,ub] = HGSparamFmincon(id,n0);

%% fmincon

[n,Gmin,flag]=fmincon(minG,n0,A,b,Aeq,beq,lb,ub,[],options);

if flag~=1 && flag~=2 
    error('Ups,... fmincon has failed in HGSeq.')
end

end

function G = mixtureGibbs(n,H,S0,T,P,R)
n = n(:);
partial = P*n/sum(n);
% Zero partial pressure skips the pressure correction in HGSs.
logp = zeros(size(n));
active = partial ~= 0;
logp(active) = log(partial(active));
G = dot(n,H - T*(S0 - R*logp));
end
