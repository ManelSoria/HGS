function HGSr
% Initialise the global gas constant R in kJ/(mol K).


% By Caleb Fuster, Manel Soria and Arnau Miró
% Last rev: 10/12/2026

global R;
if isempty(R) 
    R = 8.3144621/1000;  % [kJ/(mol*K)] 
end

end