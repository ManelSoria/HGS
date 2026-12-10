function [eln,elq] = HGSelements(name)
% Read the elemental composition of a species.
%
% :param name: One species name or index.
%
% :returns: Element symbols and corresponding atom counts per molecule.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

if isnumeric(name)
    id=name;
else
    id=HGSid(name);
end

global HGSdata;HGSload;

eln=HGSdata.ena(id);
eln=eln{1};
elq=HGSdata.nat(id);
elq=elq{1};
end