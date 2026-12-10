function [id] = HGSid(species)
% Look up species and mixture indices.
%
% :param species: Species names or one-based database indices in composition order.
%
% :returns: One-based indices in input order. Numeric inputs are returned directly.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026


if isnumeric(species)
    id=species;
    return
end

global HGSdata;HGSload;


ns=size(HGSdata.Mm,1); % Number of species
if isfield(HGSdata,'comb') && ~isempty(HGSdata.comb)
    combination = 1;
else
    combination = 0;
end

if iscell(species)    
    id = zeros(1,length(species));

    for ii = 1:length(species)
        id(ii) = find1(species{ii});
    end

    return
end

if ischar(species)
    id = find1(species);
    return
end


function id = find1(name)
    % The first species with that name, otherwise the first mixture, for example 2247 for H2O.
    id = find(strcmp(HGSdata.name,name),1);
    if isempty(id) && combination
        id = ns + find(strcmp(HGSdata.comb,name),1);
    end
    % An unknown name raises an error.
    if isempty(id)
        error('HGSid:  %s not found in the data base\n',name);
    end
end
error('uhh ? HGSid wrong data type');



end