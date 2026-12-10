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
% Last rev: 10/12/2026

spec = length(id);
global HGSdata;HGSload

%% Inequality: Ax=<b.

A = [];
b = [];


%% Equality: Aeq*x=beq.
% Reuse the matrix while the ordered species compositions match.
persistent previousNames previousCounts previousMatrix
names  = HGSdata.ena(id(:));
counts = HGSdata.nat(id(:));
if isempty(previousMatrix) || ~isequal(names,previousNames) || ~isequal(counts,previousCounts)
    labels = cellfun(@(v) v(:),names,'UniformOutput',false);
    elements = unique(vertcat(labels{:}));
    matrix = zeros(numel(elements),spec);
    for jj=1:spec
        [~,rows] = ismember(names{jj},elements);
        for kk=1:numel(rows)
            matrix(rows(kk),jj) = matrix(rows(kk),jj) + counts{jj}(kk);
        end
    end
    previousMatrix = matrix;
    previousNames  = names;
    previousCounts = counts;
end
Aeq = previousMatrix;
beq = Aeq*n0(:);

%% Lower limit: lb && Upper limit: ub

lb = zeros(spec,1);
ub = [];


end