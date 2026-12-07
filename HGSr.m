function HGSr
% Initialise the global gas constant R in kJ/(mol K).


% By Caleb Fuster, Manel Soria and Arnau Miró

global R;
if isempty(R) 
    R = 8.3144621/1000;  % [kJ/(mol*K)] 
end

end