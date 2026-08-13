function sigma = get_standard_rayleigh_cross_section(lambda_nm)
    % Convert wavelength
    lambda_um = lambda_nm * 1e-3; % μm
    lambda_m  = lambda_nm * 1e-9; % m
    
    % Inverse wavelength squared (μm^-2)
    sigma_inv2 = (1 / lambda_um)^2;
    
    % Refractive index (Bucholtz 1995, λ in μm)
    n = 1 + 1e-8 * (8342.13 + (2406030 / (130 - sigma_inv2)) + (15997 / (38.9 - sigma_inv2)));
    
    % King correction factor
    if abs(lambda_nm - 532) < 1  % 532 ± 1 nm 범위
    Fk = 1.049;
elseif abs(lambda_nm - 1064) < 1  % 1064 ± 1 nm 범위
    Fk = 1.047;
end

   fprintf('건조공기의 굴절률: %.8f\n', n)  % 소수점 8자리

    N0=2.547*1e+25;       %molecules/m3
    % Rayleigh scattering cross-section [m^2]
    sigma = (24 * pi^3 * (n^2 - 1)^2) / (lambda_m^4 * (N0)^2 * (n^2 + 2)^2) * Fk;
end
