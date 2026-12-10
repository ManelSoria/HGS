function [Tp,species,n,V2,flag,v2] = HGSisentropic(species,n0,T0,P0,Fro_Shift,typeexit,V1,options1,options2,inlet)
% Expand a mixture isentropically to a specified pressure or Mach number.
%
% :param species: Species names or one-based database indices in composition order.
% :param n0: Initial amount of each species (mol). Include candidate products at
%     zero mol.
% :param T0: Inlet temperature (K).
% :param P0: Absolute inlet pressure (bar).
% :param Fro_Shift: Composition model, 'Frozen' or 'Shifting' (local equilibrium).
% :param typeexit: 'P' for outlet pressure or 'M' for outlet Mach number.
% :param V1: Outlet pressure (bar) or Mach number according to typeexit.
% :param options1: Optional temperature solver settings.
% :param options2: Optional pressure solver settings for a specified outlet Mach
%     number. Defaults: xmin=0.1, xmax=P0, maxiter=50, epsx=0.01, epsy=0.001,
%     fchange=1 and info=0.
% :param inlet: Optional vector of inlet entropy, molar mass and enthalpy for a pressure sweep.
%
% :returns: Temperature (K), species, amounts (mol), complementary outlet quantity
%     (Mach for P, pressure in bar for M) and solver status. The status flag is 1 on
%     convergence, -1 for a failed temperature search and -3 for a failed outer
%     pressure search. An unbracketed root raises an error. The sixth output is
%     outlet velocity (m/s).

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026
  

global HGSdata; HGSload
[id] = HGSid(species);

% A misspelled composition model must not fall back to either one.
if ~strcmpi(Fro_Shift,'Shifting') && ~strcmpi(Fro_Shift,'Frozen')
    error('HGSisentropic: Fro_Shift <%s> not understood; use Shifting or Frozen',Fro_Shift);
end

if ~exist('options1','var') || isempty(options1)
   options1 = struct('xmin',300,'xmax',5000,'maxiter',50,'epsx',1,'epsy',10^(ceil(log10(max(n0)))-1)*1e-4,'fchange',25,'maxrange',1500,'info',0,'dTp',100); 
end

% Rebuild mixtures
if max(id) > length(HGSdata.Mm)
   [species,n0] = HGSrebuild(species,n0);
   [id] = HGSid(species);
end

% Compute initial entropy and enthalpy, mm

if nargin < 10
    [S,Mm1,H1] = HGSprop(id,n0,T0,P0,'S','Mm','H');
else
    S = inlet(1);
    Mm1 = inlet(2);
    H1 = inlet(3);
end
m=sum(n0)*Mm1*1e-3;
h1=H1/m;

if strcmpi(typeexit,'P')
    P1 = V1;
    [Tp,~,n,flag]=HGSeqcond(id,n0,'S',S,V1,Fro_Shift,options1); % Searching T so that S=S0 and P=P1
    % A failed temperature search returns empty outputs with its flag.
    if flag ~= 1
        Tp=[];n=[];V2=[];v2=[];
        return
    end
    [a2,H2] = HGSprop(id,n,Tp,P1,'a','H'); % Outlet properties

    h2=H2/m;
    % The expansion must lower the enthalpy to give a real velocity: returns flag=-1 otherwise.
    if ~isfinite(h1-h2) || h2 > h1
        Tp=[];n=[];V2=[];v2=[];flag=-1;
        return
    end

    v2=sqrt(2*1000*(h1-h2)); % Enthalpy must be en J/kg !

    V2=v2/a2;
elseif strcmpi(typeexit,'M')
    % To avoid problems with imaginary numbers
    if strcmpi('Frozen',Fro_Shift)
        P0=P0*0.9; 
    end
    % Change options to solve for P, imposing M
    opt2 = struct('xmin',0.1,'xmax',P0,'maxiter',50,'epsx',0.01,'epsy',0.001,'fchange',1,'info',0);
    if exist('options2','var') && ~isempty(options2)
        fields = fieldnames(options2);
        for ii = 1:length(fields)
            opt2.(fields{ii}) = options2.(fields{ii});
        end
    end
    options2 = opt2;
    % Pressure search, imposing M
    [V2,n,flag] = HGSsecant(@hastobeM,n0,options2);
    % Flag error return
    if flag~=1
        Tp=[];n=[];V2=[];v2=[];flag = flag-2;
        return
    end    
    % T calculation
    [Tp,~,n,flag]=HGSeqcond(id,n,'S',S,V2,Fro_Shift,options1);
    % A failed temperature search returns empty outputs with its flag.
    if flag ~= 1
        Tp=[];n=[];V2=[];v2=[];
        return
    end
    if nargout >= 6
        v2 = V1 * HGSprop(id,n,Tp,V2,'a');
    end
else
    error('Typeexit is not accepted by this function. Only accepted P and M')
end

    function [zeroM,n] = hastobeM(Pstar,n)
        function [zeroS,n] = hastobeS(Tstar,n)
            if strcmpi(Fro_Shift,'Shifting')
               [~,n,~] = HGSeq(id,n,Tstar,Pstar);
            end
            S1 = HGSprop(id,n,Tstar,Pstar,'S'); 
            zeroS = (S1 - S);   
        end          
        [Tstar,n,flags] = HGSsecant(@hastobeS,n,options1);
        if flags~=1
            error('uhhh error in hastobeM HGSsecant failed flag=%d \n',flags);
        end
        [a,H2] = HGSprop(id,n,Tstar,Pstar,'a','H');   
        vtrial=sqrt(2*1000*(h1-H2/m));
        M1 = vtrial/a;
        zeroM = V1 - M1;
        %fprintf('Pstar=%e Tstar=%e n(3)=%e V1(goal)=%e M=%e \n',Pstar,Tstar,n(3),V1,M1);
    end

end