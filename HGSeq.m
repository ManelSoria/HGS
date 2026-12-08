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
minG = @(n) HGSprop(id,n,T,P,'G');

% Parameters
[A,b,Aeq,beq,lb,ub] = HGSparamFmincon(id,n0);

%% fmincon

[n,Gmin,flag]=fmincon(minG,n0,A,b,Aeq,beq,lb,ub,[],options);

if flag~=1 && flag~=2 
    error('Ups,... fmincon has failed in HGSeq.')
end

end