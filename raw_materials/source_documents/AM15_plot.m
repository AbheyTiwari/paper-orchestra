AM15 = readtable('am15g.csv');

figure('Color','w');
plot(AM15.lam_nm, AM15.am15g_W_m2_nm, 'LineWidth', 1.5);
xlabel('Wavelength (nm)');
ylabel('Spectral Irradiance (W/m²/nm)');
title('AM1.5G Solar Spectrum');
grid on; box on;