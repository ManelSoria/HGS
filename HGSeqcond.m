function [Tp,species,n,flag] = HGSeqcond(species,n0,type,V0,P,Fro_Shift,options)
% Solve for a temperature at specified enthalpy or entropy.
%
% :param species: Species names or one-based database indices in composition order.
% :param n0: Initial amount of each species (mol). Include candidate products at
%     zero mol.
% :param type: 'H' for total enthalpy or 'S' for total entropy.
% :param V0: Target enthalpy (kJ) or entropy (kJ/K).
% :param P: Absolute pressure (bar).
% :param Fro_Shift: Composition model, 'Frozen' or 'Shifting' (local equilibrium).
%     Defaults to shifting.
% :param options: Optional secant solver settings. xmin and xmax bound the root,
%     maxiter limits iterations, and epsx and epsy set tolerances on the root and
%     residual.
%
% :returns: Temperature (K), species, amounts (mol) and solver status. The status
%     flag is 1 on convergence and -1 for a failed search. An unbracketed root
%     raises an error.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026


if type~='H' && type~='S'
    error('Wrong type = %s',type);
end

global HGSdata; HGSload
[id] = HGSid(species);

% Rebuild mixtures
if max(id) > length(HGSdata.Mm)
   [species,n0] = HGSrebuild(species,n0);
   [id] = HGSid(species);
end

%% Options

def.xmin = 300;
def.xmax = 4000;
def.maxiter = 200;
def.epsx = 0.1;
def.epsy = 1;
def.fchange = 5;
def.info = 0;
def.dTp = 100;

if exist('options','var') && ~isempty(options)
    fields = fieldnames(options);
    for ii = 1:length(fields)
        def.(fields{ii}) = options.(fields{ii});
    end
end

options = def;

if ~exist('Fro_Shift','var') || strcmpi(Fro_Shift,'')
    Fro_Shift = 'Shifting';
end
% A misspelled composition model must not fall back to either one.
if ~strcmpi(Fro_Shift,'Shifting') && ~strcmpi(Fro_Shift,'Frozen')
    error('HGSeqcond: Fro_Shift <%s> not understood; use Shifting or Frozen',Fro_Shift);
end

%% Secant method resolution

[Tp,n,flag] = HGSsecant(@hastobezero,n0,options);


    function [H,n] = hastobezero(T,n)
        if strcmpi(Fro_Shift,'Shifting')
            [~,n,~]=HGSeq(id,n,T,P,[]);
        end
        [H] = HGSprop(id,n,T,P,type)-V0;
    end

    

end


