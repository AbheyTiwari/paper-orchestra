% Load digitized data: column 1 = wavelength, column 2 = absorption coefficient
CuPc = readmatrix('CuPc.csv');
MPP  = readmatrix('M-PP.csv');

% Remove any invalid rows
CuPc = CuPc(all(isfinite(CuPc), 2), :);
MPP  = MPP(all(isfinite(MPP), 2), :);

% Sort data by wavelength
CuPc = sortrows(CuPc, 1);
MPP  = sortrows(MPP, 1);

% Plot the reconstructed absorption spectra
figure('Color', 'w');

plot(CuPc(:,1), CuPc(:,2), 'o-', ...
    'LineWidth', 1.4, 'MarkerSize', 4, ...
    'DisplayName', 'CuPc');
hold on;

plot(MPP(:,1), MPP(:,2), 's-', ...
    'LineWidth', 1.4, 'MarkerSize', 4, ...
    'DisplayName', 'M-PP');

xlabel('Wavelength (nm)');
ylabel('Absorption coefficient (digitized scale)');
title('Absorption Spectra of CuPc and M-PP');

legend('Location', 'best');
grid on;
box on;
xlim([350 850]);

hold off;
