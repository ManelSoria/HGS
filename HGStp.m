function [Tp,species,n,flag] = HGStp(species,n0,type,V0,P,options)
% Find the adiabatic reaction temperature at fixed pressure and inlet enthalpy.
%
% :param species: Species names or one-based database indices in composition order.
% :param n0: Initial amount of each species (mol). Include candidate products at
%     zero mol.
% :param type: 'T' for inlet temperature or 'H' for total inlet enthalpy.
% :param V0: Inlet temperature (K) or total enthalpy (kJ), according to type.
% :param P: Absolute pressure (bar).
% :param options: Optional secant solver settings. xmin and xmax bound the root,
%     maxiter limits iterations, and epsx and epsy set tolerances on the root and
%     residual.
%
% :returns: Temperature (K), species, amounts (mol) and solver status. The status
%     flag is 1 on convergence and -1 for a failed search. An unbracketed root
%     raises an error.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

% type = 'H' or 'T'
if type~='H' && type~='T'
    error('Wrong type = %s',type);
end

if ~exist('options','var')
   options = []; 
end

global HGSdata; HGSload
[id] = HGSid(species);

% Rebuild mixtures
if max(id) > length(HGSdata.Mm)
   [species,n0] = HGSrebuild(species,n0);
   [id] = HGSid(species);
end

% Compute initial enthalpy
if type=='T'
    H = HGSprop(id,n0,V0,P,'H');
else
    H = V0;
end

[Tp,~,n,flag]=HGSeqcond(id,n0,'H',H,P,'Shifting',options);

end
