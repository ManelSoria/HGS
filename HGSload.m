function HGSload
% Load HGSdata.mat into the global HGSdata structure if it is not already loaded.


% By Caleb Fuster, Manel Soria and Arnau Miró

global HGSdata;
if ~isstruct(HGSdata) 
    try
        load('HGSdata')
    catch
       error('HGSdata.mat can not be find in the current paths.\n Use HGSdataDownload to create the data') 
    end
end

end

