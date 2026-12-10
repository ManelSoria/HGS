function [species,n0] = HGSrebuild(species,n0)
% Expand named mixtures and sum the amounts of repeated species.
%
% Each mixture is expanded where it appears, and a repeated species is merged into
% its first appearance, so {'RP1','air7921','O2'} gives
% {'C10H22','C10H18','N2','O2'}.
%
% :param species: Species names or one-based database indices in composition order.
% :param n0: Amount of each input component (mol).
%
% :returns: Expanded species and corresponding amounts (mol), in order of first
%     appearance.

% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026



global HGSdata; HGSload;

if isnumeric(species)
    for ii=1:length(species)
        if species(ii)<=length(HGSdata.Mm)
            nspec{ii} = HGSdata.name{species(ii)};
        else
            nspec{ii} = HGSdata.comb{species(ii)-length(HGSdata.Mm)};
        end
    end
    species = nspec;
end

if ischar(species)
   species = {species};
end

% Rows, so that column inputs index like row inputs below.
species = reshape(species,1,[]);
n0 = reshape(n0,1,[]);


jj = 1;
while jj <= length(species)
   id = HGSid(species{jj});
   if id > length(HGSdata.Mm)
       for ii=1:length(HGSdata.comb)
           if strcmp(HGSdata.comb{ii},species{jj})
                newspecies = species(1,1:jj-1);
                newn = n0(1,1:jj-1);              

                for kk=1:length(HGSdata.cspec{ii})
                    newspecies(jj+(kk-1)) = HGSdata.cspec{ii}(kk);  
                    newn(jj+(kk-1)) = n0(jj)/100*HGSdata.cper{ii}(kk);
                end

                species = [newspecies, species{1,jj+1:end}];
                n0 = [newn, n0(1,jj+1:end)];

           end
       end
   else
       jj = jj+1;
   end   
end

% Merge a repeated species into its first appearance.
[Elem,~,map] = unique(species,'stable');
if length(Elem) ~= length(species)
    n0 = accumarray(map(:),n0(:)).';
    species = Elem;
end

end