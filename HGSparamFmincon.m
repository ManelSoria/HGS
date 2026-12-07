function [A,b,Aeq,beq,lb,ub] = HGSparamFmincon(id,n0)
% Build the constraints for Gibbs energy minimisation.
%
% :param id: Species indices in composition order.
% :param n0: Initial amount of each species (mol). Include candidate products at
%     zero mol.
%
% :returns: Empty inequality matrix and vector, elemental balance matrix and totals,
%     zero lower bounds and an empty upper bound.

% By Caleb Fuster, Manel Soria and Arnau Miró

spec = length(id);
global HGSdata;HGSload

%% Inequality: Ax=<b.

A = [];
b = [];


%% Equality: Aeq*x=beq.
% Mass conservation of elemts must be complished
Elem = {};
for ii=1:spec
    for jj = 1:length(HGSdata.ena{id(ii)})
        Elem = [Elem; HGSdata.ena{id(ii)}{jj}];
    end
end

Elem = unique(Elem);
Lelem = length(Elem);
Aeq = zeros(Lelem,spec);
beq = zeros(Lelem,1);


for ii=1:Lelem
    for jj=1:spec
        for kk=1:length(HGSdata.ena{id(jj)})
            if strcmp(HGSdata.ena{id(jj)}{kk},Elem{ii,1})
                beq(ii,1) = beq(ii,1) + n0(jj)*HGSdata.nat{id(jj)}(kk);
                Aeq(ii,jj) = HGSdata.nat{id(jj)}(kk);
            end
        end
    end
end




%% Lower limit: lb && Upper limit: ub

lb = zeros(spec,1);
ub = [];


end