function  HGSsubtMixture(name)
% Remove a named mixture from the global database.
%
% :param name: Existing mixture name.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

global HGSdata; HGSload


% Check if no species or mixture use the name
try
    [id] = HGSid(name);
catch
    error('Ups,.. this name is not used in HGSdata')
end
% Only a mixture can be removed, not a species.
if id <= length(HGSdata.Mm)
    error('HGSsubtMixture: <%s> is a species, not a mixture',name);
end

del = id - length(HGSdata.Mm);

HGSdata.comb(del) = [];
HGSdata.cspec(del) = [];
HGSdata.cper(del) = [];

end