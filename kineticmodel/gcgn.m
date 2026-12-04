function z = gcgn(v)
    % Compute nitrogen fixation efficiency gC/gN
    % Input: flux vector v (length 68) from nodModel_Flux
    CO2fluxout = v(15,:) + v(12,:) + v(30,:) + v(31,:) + ...
                 v(24,:).*4 + v(33,:).*4 + v(35,:).*4 + v(61,:).*2 + v(67,:);
    CO2fluxin = v(54,:) + v(22,:);
    CO2efflux = CO2fluxout - CO2fluxin;
    NH4fluxout = v(68,:);
    z = 12 * CO2efflux ./ (14 * 4 * NH4fluxout);
end
