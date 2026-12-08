function  HGSsubtMixture(name)
% Remove a named mixture from the global database.
%
% :param name: Existing mixture name.

% By Caleb Fuster, Manel Soria and Arnau Miró

global HGSdata; HGSload


% Check if no species or mixture use the name
try
    [id] = HGSid(name);
catch
    error('Ups,.. this name is not used in HGSdata')
end

del = id - length(HGSdata.Mm);

HGSdata.comb(del) = [];
HGSdata.cspec(del) = [];
HGSdata.cper(del) = [];

end