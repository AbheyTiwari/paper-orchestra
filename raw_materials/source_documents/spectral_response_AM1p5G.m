%% SPECTRAL RESPONSE OF CuPc / M-PP BILAYER SOLAR CELLS
% Reproduces the Spectral Response slide using the existing CSV files.
% Creates ONE standard MATLAB figure (figure('Color','w')).
%
% Required input files (the script accepts either plain or uploaded names):
%   am15g.csv   or am15g(3).csv
%   CuPc.csv    or CuPc(2).csv
%   M-PP.csv    or M-PP(1).csv
%
% Model basis: Wagner, Fritz & Bottcher (1993), exciton diffusion model.
% The collection-probability method is used to calculate the probability
% that an exciton generated at x reaches the dissociation interface.
%
% IMPORTANT ASSUMPTIONS:
%   - Digitized absorption values are in units of 10^5 cm^-1.
%   - Model wavelength window: 350-850 nm, matching the absorption data.
%   - AM1.5G irradiance is multiplied by 0.95 to represent about 950 W/m^2.
%   - eta_g = eta_d = 1 are ideal assumptions from the reference model.
%   - L_D = 10 nm in both layers.
%   - System 1: 28 nm CuPc / 35 nm M-PP.
%   - System 2: 27 nm M-PP / 33 nm CuPc.
%   - Beer-Lambert optical attenuation; no thin-film interference.
%
% The photon-flux curve on the right axis is NORMALIZED and scaled solely
% for visual overlay. It is not an absolute photon-flux axis.

clear;
clc;

%% 1. LOCATE AND LOAD THE EXISTING CSV FILES
amFile = findInputFile({'am15g.csv','am15g(3).csv','am15g(2).csv'});
cuFile = findInputFile({'CuPc.csv','CuPc(2).csv','CuPc(1).csv'});
mpFile = findInputFile({'M-PP.csv','M-PP(1).csv','M-PP(2).csv'});

AM15 = readtable(amFile);
requiredColumns = {'lam_nm','am15g_W_m2_nm'};
assert(all(ismember(requiredColumns, AM15.Properties.VariableNames)), ...
    'AM1.5G CSV must contain columns lam_nm and am15g_W_m2_nm.');

CuPc = cleanDigitized(readmatrix(cuFile));
MPP  = cleanDigitized(readmatrix(mpFile));

%% 2. PREPARE AM1.5G AND CONVERT IRRADIANCE TO PHOTON FLUX
lambdaAll = AM15.lam_nm(:);
Eraw = AM15.am15g_W_m2_nm(:);
valid = isfinite(lambdaAll) & isfinite(Eraw) & Eraw >= 0;
lambdaAll = lambdaAll(valid);
Eraw = Eraw(valid);
[lambdaAll,order] = sort(lambdaAll);
Eraw = Eraw(order);

P_before = trapz(lambdaAll,Eraw);  % W/m^2, full supplied spectrum
irradianceScale = 0.95;
Efull = irradianceScale .* Eraw;
P_after = trapz(lambdaAll,Efull);

% Restrict calculation to the wavelength span supported by the digitized
% absorption data. The 0.95 scale is applied to the full spectrum BEFORE
% selecting this spectral window, so 350-850 nm is not renormalized to 950.
keep = lambdaAll >= 350 & lambdaAll <= 850;
lambda_nm = lambdaAll(keep);
E_W_m2_nm = Efull(keep);

h = 6.62607015e-34;       % Planck constant, J*s
c0 = 299792458;           % speed of light, m/s
q = 1.602176634e-19;      % elementary charge, C

% photons/(cm^2*s*nm); wavelength converted from nm to m, area m^-2 to cm^-2.
phi0 = E_W_m2_nm .* (lambda_nm*1e-9) ./ (h*c0) ./ 1e4;

%% 3. INTERPOLATE THE DIGITIZED ABSORPTION COEFFICIENTS
% CSV ordinate scale is 10^5 cm^-1, so multiply by 1e5.
% Use the project's current interpolation choices: PCHIP for CuPc,
% linear for M-PP. Do not extrapolate outside the digitized data range.
alphaCu = interp1(CuPc(:,1),CuPc(:,2)*1e5,lambda_nm,'pchip',NaN);
alphaMP = interp1(MPP(:,1), MPP(:,2)*1e5, lambda_nm,'linear',NaN);
alphaCu(~isfinite(alphaCu)) = 0;
alphaMP(~isfinite(alphaMP)) = 0;
alphaCu = max(alphaCu,0);
alphaMP = max(alphaMP,0);

%% 4. MODEL PARAMETERS AND LAYER STACKS
L1_cm = 10e-7;  % 10 nm, converted to cm
L2_cm = 10e-7;
eta_g = 1.0;    % ideal exciton generation yield
eta_d = 1.0;    % ideal interface dissociation yield

% Column 1 = CuPc first; column 2 = M-PP first.
d1_nm = [28, 27];
d2_nm = [35, 33];

% Storage for wavelength-resolved photocurrent and spectral collection yield.
nLam = numel(lambda_nm);
Jspec_A_m2_nm = zeros(nLam,2);
etaSpectral = zeros(nLam,2);

for s = 1:2
    if s == 1
        % System 1: light encounters CuPc first, then M-PP.
        alpha1 = alphaCu;
        alpha2 = alphaMP;
        systemName = '28 nm CuPc / 35 nm M-PP'; %#ok<NASGU>
    else
        % System 2: light encounters M-PP first, then CuPc.
        alpha1 = alphaMP;
        alpha2 = alphaCu;
        systemName = '27 nm M-PP / 33 nm CuPc'; %#ok<NASGU>
    end

    d1_cm = d1_nm(s)*1e-7;
    d2_cm = d2_nm(s)*1e-7;

    % Spatial grids for the two layers. Coordinates in each layer begin at
    % that layer's illuminated face. The interlayer interface is at x=d1
    % in layer 1 and x=0 in layer 2.
    x1 = linspace(0,d1_cm,501);
    x2 = linspace(0,d2_cm,501);

    % W_back: collection interface at x=d1 in layer 1.
    Wback = sinh(x1/L1_cm) ./ sinh(d1_cm/L1_cm);

    % W_front: collection interface at x=0 in layer 2.
    Wfront = sinh((d2_cm-x2)/L2_cm) ./ sinh(d2_cm/L2_cm);

    for k = 1:nLam
        incidentFlux = phi0(k);  % photons/(cm^2*s*nm)

        % Local generation rates in layer 1 and layer 2.
        G1 = eta_g .* alpha1(k) .* incidentFlux .* exp(-alpha1(k).*x1);

        % Beer-Lambert filtering by layer 1: transmitted light entering layer 2.
        fluxAtLayer2 = incidentFlux .* exp(-alpha1(k)*d1_cm);
        G2 = eta_g .* alpha2(k) .* fluxAtLayer2 .* exp(-alpha2(k).*x2);

        % Collection-probability quadrature: integrate generation times
        % collection probability over the depth of each layer.
        collected1 = trapz(x1,G1.*Wback);
        collected2 = trapz(x2,G2.*Wfront);

        % Current per wavelength interval: A/cm^2/nm, then convert to A/m^2/nm.
        Jspec_A_cm2_nm = q*eta_d*(collected1+collected2);
        Jspec_A_m2_nm(k,s) = Jspec_A_cm2_nm*1e4;
    end

    % Spectral collection yield / model EQE = collected-electron current
    % divided by the current corresponding to every incident photon collected.
    denominator = q .* phi0 .* 1e4;  % A/m^2/nm
    validPhi = denominator > 0;
    etaSpectral(validPhi,s) = Jspec_A_m2_nm(validPhi,s) ./ denominator(validPhi);
end

%% 5. INTEGRATED Jsc AND PEAK SPECTRAL YIELD
% Integrate spectral current over wavelength. A/m^2 -> mA/cm^2 by dividing by 10.
Jsc_A_m2 = trapz(lambda_nm,Jspec_A_m2_nm,1);
Jsc_mA_cm2 = Jsc_A_m2/10;
[peakYield,peakIndex] = max(etaSpectral,[],1);
peakLambda_nm = lambda_nm(peakIndex);

fprintf('\nSPECTRAL RESPONSE MODEL\n');
fprintf('Input files: %s, %s, %s\n',amFile,cuFile,mpFile);
fprintf('Integrated AM1.5G irradiance before scaling: %.3f W/m^2\n',P_before);
fprintf('Integrated AM1.5G irradiance after 0.95 scale: %.3f W/m^2\n',P_after);
fprintf('Model spectral window: %.0f-%.0f nm\n',min(lambda_nm),max(lambda_nm));
fprintf('Diffusion lengths: L1 = 10 nm, L2 = 10 nm\n');
fprintf('\nSystem 1 (28 nm CuPc / 35 nm M-PP):\n');
fprintf('  Integrated Jsc = %.4f mA/cm^2\n',Jsc_mA_cm2(1));
fprintf('  Peak spectral yield = %.2f%% at %.0f nm\n',100*peakYield(1),peakLambda_nm(1));
fprintf('\nSystem 2 (27 nm M-PP / 33 nm CuPc):\n');
fprintf('  Integrated Jsc = %.4f mA/cm^2\n',Jsc_mA_cm2(2));
fprintf('  Peak spectral yield = %.2f%% at %.0f nm\n',100*peakYield(2),peakLambda_nm(2));
fprintf('\nNOTE: absorption is digitized; eta_g = eta_d = 1 are ideal assumptions.\n');

%% 6. ONE STANDARD MATLAB FIGURE: SPECTRAL RESPONSE + AM1.5G OVERLAY
figure('Color','w');
hold on;

% Left axis: wavelength-dependent collection yield / model EQE (fraction).
yyaxis left
plot(lambda_nm,etaSpectral(:,1),'-','LineWidth',1.7, ...
    'DisplayName','28 nm CuPc / 35 nm M-PP');
plot(lambda_nm,etaSpectral(:,2),'-','LineWidth',1.7, ...
    'DisplayName','27 nm M-PP / 33 nm CuPc');
xlabel('Wavelength, \lambda (nm)');
ylabel('Spectral collection yield (fraction)');
yMax = max(0.22,1.08*max(etaSpectral(:)));
ylim([0 yMax]);

% Right axis: normalized and visually scaled AM1.5G photon flux.
% This is explicitly an overlay, not an absolute flux scale.
yyaxis right
phiOverlay = phi0 ./ max(phi0) .* 0.20;
plot(lambda_nm,phiOverlay,':','LineWidth',1.35, ...
    'DisplayName','AM1.5G photon flux (scaled overlay)');
ylabel('AM1.5G photon flux (scaled for visual overlay)');
ylim([0 yMax]);

xlabel('Wavelength, \lambda (nm)');
title('Spectral Collection Yield under AM1.5G');
xlim([350 850]);
grid on;
box on;
legend('Location','best','Interpreter','none');
set(gca,'FontName','Arial','FontSize',10,'Layer','top');
hold off;

%% LOCAL FUNCTIONS
function f = findInputFile(candidates)
    for ii = 1:numel(candidates)
        if isfile(candidates{ii})
            f = candidates{ii};
            return;
        end
    end
    error('Could not find any of these input files: %s',strjoin(candidates,', '));
end

function dataOut = cleanDigitized(dataIn)
    assert(size(dataIn,2)>=2, ...
        'Absorption CSV must contain wavelength and absorption columns.');
    dataIn = dataIn(:,1:2);
    dataIn = dataIn(all(isfinite(dataIn),2),:);
    dataIn = sortrows(dataIn,1);

    % Merge near-duplicate wavelengths after rounding to 0.1 nm.
    xr = round(dataIn(:,1),1);
    [~,~,g] = unique(xr);
    x = accumarray(g,dataIn(:,1),[],@mean);
    y = accumarray(g,dataIn(:,2),[],@mean);

    % Clip small negative digitization/baseline artifacts.
    y = max(y,0);
    dataOut = sortrows([x y],1);
end
