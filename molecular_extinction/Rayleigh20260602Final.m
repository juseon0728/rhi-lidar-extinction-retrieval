%% ========================================================================
%% Monte Carlo 시뮬레이션: AWS 실측값 반영 + 불확실성 분석
%% ========================================================================

clear; clc; close all;

%% 1. Grid 데이터 로드
fprintf('========== Grid 파일 로드 및 분석 ==========\n');

grid_file = 'E:\논문\2. 라이다 고도 보정\code\Grid20260602.xlsx';
if ~exist(grid_file, 'file')
    error('Grid.xlsx 파일을 찾을 수 없습니다.');
end

grid_data = readtable(grid_file, 'Sheet', 'Sheet1');
fprintf('Grid 데이터 로드 완료: %d개 데이터 포인트\n', height(grid_data));

% ★ 수정: Column 순서 = [Angle, X, Z]
angle_coords = grid_data{:,1};   % 고각 (°)
x_coords     = grid_data{:,2};   % 수평거리 (m)
z_coords     = grid_data{:,3};   % 고도 (m a.s.l.)

unique_heights = unique(z_coords);
unique_heights = sort(unique_heights);



%% 2. AWS 데이터 로드
%% 2. ASOS 데이터 로드  ← 기존 AWS 로드 부분 교체
asos_file = 'E:\논문\2. 라이다 고도 보정\Met\ASOS_Busan_Final_Juseon수정.csv';

% ★ 라이다 관측 시간대만 추출 (필요 시 범위 조정)
% time_range = [datetime('2025-07-16 08:00'), datetime('2025-08-03 23:00')];
% asos_data = load_asos_data(asos_file, time_range);

% 전체 기간 사용 시:
asos_data = load_asos_data(asos_file);

% ★ 변수명 호환 (기존 aws_data → asos_data로 전달)
aws_data = asos_data;  % 하위 함수들이 aws_data 필드명 사용하므로 유지

%% 관측소 고도 수정
% 영도 AWS(66m) → 부산 ASOS 159번 (해발 70m)
station_height = 70;  % m a.s.l. ← 기상청 부산 관측소 공식 고도

%% 3. 상수 및 파장 설정
constants = define_physical_constants();
wavelengths = [532, 1064];

%% 4. ISA + AWS 보정 온도/압력 프로파일
isa_data = load_isa_model();

[temperature, pressure] = interpolate_isa_profile_with_aws(unique_heights, ...
    isa_data, aws_data, station_height);

%% 5. Rayleigh 산란 단면적
sigma_rayleigh = zeros(1,length(wavelengths));
for i = 1:length(wavelengths)
    sigma_rayleigh(i) = get_standard_rayleigh_cross_section(wavelengths(i));
end

%% 6. Molecular Extinction 계산
molecular_extinction = zeros(length(unique_heights), length(wavelengths));
for i = 1:length(wavelengths)
    N = pressure./(constants.kB .* temperature);
    molecular_extinction(:,i) = N .* sigma_rayleigh(i); % m^-1
end

%% 7. results 구조 생성
results.aws.temp_C_mean = aws_data.temp_C_mean;
results.aws.pressure_hPa_mean = aws_data.pressure_hPa_mean;
results.aws.station_height = station_height;

results.molecular.heights_km = unique_heights/1000;
results.molecular.temperature_K = temperature;
results.molecular.pressure_hPa = pressure/100;
results.molecular.extinction_km = molecular_extinction * 1000; % km^-1
results.grid_data.angle_coords = angle_coords;   % 고각
results.grid_data.x_coords     = x_coords;       % ★ 수평거리(m) ← 이게 핵심
results.grid_data.z_coords     = z_coords;       % ★ 고도(m)
results.grid_mapping.molecular_extinction_km = molecular_extinction * 1000;

%% 8. Monte Carlo 불확실성 시나리오
% AWS 센서 불확실성 기반
temp_uncertainty = 0.3;              % K (AWS 센서 정확도 ±0.3K)
press_scenarios = [50, 100, 300];    % Pa (±0.05, ±0.1, ±0.3 hPa)
mc_trials = 50000;

subsample_factor = max(1, round(length(unique_heights)/200));
h_idx = 1:subsample_factor:length(unique_heights);
h_sample = unique_heights(h_idx);
T_sample = temperature(h_idx);
P_sample = pressure(h_idx);

scenario_results = struct();

for ps = 1:length(press_scenarios)
    mc_params.temp_uncertainty = temp_uncertainty;
    mc_params.press_uncertainty = press_scenarios(ps);
    mc_params.num_trials = mc_trials;

    fprintf('\n[시나리오 %d] 압력 불확실성 ±%d Pa 실행 중...\n', ps, press_scenarios(ps));

    uncertainty_results = perform_monte_carlo_simulation(h_sample, ...
        T_sample, P_sample, sigma_rayleigh, constants, mc_params);

    scenario_results(ps).pressure_uncertainty = press_scenarios(ps);
    scenario_results(ps).mean_extinction = uncertainty_results.extinction;
    scenario_results(ps).std_extinction = uncertainty_results.std_dev;
end



%% 10. 엑셀 출력
export_results_to_excel(results, scenario_results, h_sample, wavelengths, ...
                        'Rayleigh_Analysis_AWS_Yeongdo_20260602.xlsx');

fprintf('\n========== 분석 완료 ==========\n');


%% ============================================================
% Figure 1. Molecular extinction coefficient distribution
% 532 nm and 1064 nm
% Publication-quality version
% ============================================================
close all
% Required variables:
% results.grid_data.x_coords
% results.grid_data.z_coords
% results.molecular.heights_km
% results.molecular.extinction_km
% Ext_interp_532
% Ext_interp_1064
Z_grid = results.grid_data.z_coords;
Z_unique = results.molecular.heights_km * 1000;

Ext_interp_532 = interp1(Z_unique, results.molecular.extinction_km(:,1), Z_grid, 'linear', 'extrap');
Ext_interp_1064 = interp1(Z_unique, results.molecular.extinction_km(:,2), Z_grid, 'linear', 'extrap');


% 1. Prepare data
x_km = results.grid_data.x_coords(:) / 1000;   % horizontal distance [km]
z_km = results.grid_data.z_coords(:) / 1000;   % altitude [km a.s.l.]

alpha532  = Ext_interp_532(:);        % [km^-1]
alpha1064 = Ext_interp_1064(:) * 1e4; % scaled to 10^-4 km^-1

% Display altitude range
zmax_plot = 2.5;

valid532 = isfinite(x_km) & isfinite(z_km) & isfinite(alpha532)  & z_km <= zmax_plot;
valid1064 = isfinite(x_km) & isfinite(z_km) & isfinite(alpha1064) & z_km <= zmax_plot;


% 2. Interpolation grid

xq = linspace(min(x_km), max(x_km), 500);
zq = linspace(0, zmax_plot, 300);
[Xq, Zq] = meshgrid(xq, zq);

F532 = scatteredInterpolant(x_km(valid532), ...
                            z_km(valid532), ...
                            alpha532(valid532), ...
                            'natural', 'none');

F1064 = scatteredInterpolant(x_km(valid1064), ...
                             z_km(valid1064), ...
                             alpha1064(valid1064), ...
                             'natural', 'none');

A532_grid  = F532(Xq, Zq);
A1064_grid = F1064(Xq, Zq);


% 3. Color limits
% Use either percentile-based limits or fixed limits.


% Recommended: percentile-based limits for robust visualization
clim532  = prctile(alpha532(valid532),  [2 98]);
clim1064 = prctile(alpha1064(valid1064), [2 98]);

% If you want fixed limits for exact reproducibility, use this instead:
% clim532  = [0.0105 0.0123];
% clim1064 = [6.4 7.5];

% 4. Figure settings

fig2 = figure('Units', 'centimeters', ...
              'Position', [2 2 18 7.8], ...
              'Color', 'w', ...
              'Renderer', 'painters');

tl = tiledlayout(fig2, 1, 2, ...
                 'TileSpacing', 'compact', ...
                 'Padding', 'compact');

fontName = 'Arial';
fontSize = 10;
labelSize = 9.5;
titleSize = 10;

% Panel (a): 532 nm

ax1 = nexttile;

contourf(Xq, Zq, A532_grid, 40, 'LineStyle', 'none');
colormap(ax1, turbo);
caxis(clim532);

xlim([min(xq) max(xq)]);
ylim([0 zmax_plot]);

xlabel('Horizontal distance (km)', ...
       'FontName', fontName, 'FontSize', labelSize, 'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, 'FontSize', labelSize, 'FontWeight', 'bold');

% title('532 nm', ...
%       'FontName', fontName, ...
%       'FontSize', titleSize, ...
%       'FontWeight', 'bold');

set(ax1, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

yticks(0:0.5:zmax_plot);
grid on;
ax1.GridAlpha = 0.15;

cb1 = colorbar;
cb1.Label.String = '\alpha_{mol} (km^{-1})';
cb1.Label.FontName = fontName;
cb1.Label.FontSize = labelSize;
cb1.FontName = fontName;
cb1.FontSize = fontSize;
cb1.LineWidth = 0.8;

text(0.03, 0.95, '(a)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', 10, ...
     'FontWeight', 'bold', ...
     'Color', 'k', ...
     'BackgroundColor', 'w', ...
     'Margin', 1.5);


% Panel (b): 1064 nm

ax2 = nexttile;

contourf(Xq, Zq, A1064_grid, 40, 'LineStyle', 'none');
colormap(ax2, turbo);
caxis(clim1064);

xlim([min(xq) max(xq)]);
ylim([0 zmax_plot]);

xlabel('Horizontal distance (km)', ...
       'FontName', fontName, 'FontSize', labelSize, 'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, 'FontSize', labelSize, 'FontWeight', 'bold');

% title('1064 nm', ...
%       'FontName', fontName, ...
%       'FontSize', titleSize, ...
%       'FontWeight', 'bold');

set(ax2, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

yticks(0:0.5:zmax_plot);
grid on;
ax2.GridAlpha = 0.15;

cb2 = colorbar;
cb2.Label.String = '\alpha_{mol} (\times10^{-4} km^{-1})';
cb2.Label.FontName = fontName;
cb2.Label.FontSize = labelSize;
cb2.FontName = fontName;
cb2.FontSize = fontSize;
cb2.LineWidth = 0.8;

text(0.03, 0.95, '(b)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', 10, ...
     'FontWeight', 'bold', ...
     'Color', 'k', ...
     'BackgroundColor', 'w', ...
     'Margin', 1.5);


% 5. Export

exportgraphics(fig2, 'Figure2_molecular_extinction.pdf', ...
               'ContentType', 'vector');

exportgraphics(fig2, 'Figure2_molecular_extinction.png', ...
               'Resolution', 600);


%% ============================================================
% Supplementary Figure S1
% Meteorological correction effect
% ISA vs meteorological-observation-corrected profiles
% ============================================================

%% -----------------------------
% 1. Data preparation
%% -----------------------------
h_km = results.molecular.heights_km(:);  % altitude [km a.s.l.]

% ISA profiles interpolated onto lidar altitude grid
T_isa = interp1(isa_data.height(:), ...
                isa_data.temperature(:), ...
                h_km * 1000, ...
                'linear', 'extrap');     % [K]

P_isa = interp1(isa_data.height(:), ...
                isa_data.pressure(:), ...
                h_km * 1000, ...
                'linear', 'extrap');     % [Pa]

% Corrected profiles
T_corr = results.molecular.temperature_K(:);       % [K]
P_corr = results.molecular.pressure_hPa(:);        % [hPa]

% ISA pressure in hPa
P_isa_hPa = P_isa / 100;

% Molecular extinction from ISA
N_isa = P_isa ./ (constants.kB .* T_isa);            % [m^-3]

alpha_isa_532  = N_isa .* sigma_rayleigh(1) * 1000; % [km^-1]
alpha_isa_1064 = N_isa .* sigma_rayleigh(2) * 1000; % [km^-1]

% Corrected molecular extinction
alpha_corr_532  = results.molecular.extinction_km(:,1); % [km^-1]
alpha_corr_1064 = results.molecular.extinction_km(:,2); % [km^-1]

% Surface observation marker
if isfield(results, 'aws') && isfield(results.aws, 'station_height')
    station_height_plot = results.aws.station_height / 1000; % [km]
else
    station_height_plot = station_height / 1000;             % [km]
end

T_station = aws_data.temp_C_mean + 273.15;  % [K]
P_station = aws_data.pressure_hPa_mean;     % [hPa]

% Plot altitude range
zmax_plot = 2.5;
idx_z = h_km <= zmax_plot;

%% -----------------------------
% 2. Figure settings
%% -----------------------------
figS1 = figure('Units', 'centimeters', ...
               'Position', [2 2 18 7.5], ...
               'Color', 'w', ...
               'Renderer', 'painters');

tl = tiledlayout(figS1, 1, 3, ...
                 'TileSpacing', 'compact', ...
                 'Padding', 'compact');

fontName  = 'Arial';
fontSize  = 8.5;
labelSize = 9.5;
panelSize = 10;

% Colors
cISA    = [0.35 0.35 0.35];
c532    = [0.00 0.25 0.80];
c1064   = [0.80 0.10 0.10];
cObs    = [0.05 0.05 0.05];

%% ============================================================
% Panel (a): Temperature
%% ============================================================
ax1 = nexttile;

plot(T_isa(idx_z), h_km(idx_z), ...
     '--', 'Color', cISA, 'LineWidth', 1.5, ...
     'DisplayName', 'ISA');
hold on;

plot(T_corr(idx_z), h_km(idx_z), ...
     '-', 'Color', c532, 'LineWidth', 2.0, ...
     'DisplayName', 'Corrected');

scatter(T_station, station_height_plot, ...
        34, cObs, 'filled', ...
        'MarkerEdgeColor', 'w', ...
        'DisplayName', 'Surface obs.');

xlabel('Temperature (K)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, 'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, 'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

set(ax1, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax1.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

% Panel label inside plot
text(0.04, 0.95, '(a)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top');

%% ============================================================
% Panel (b): Pressure
%% ============================================================
ax2 = nexttile;

plot(P_isa_hPa(idx_z), h_km(idx_z), ...
     '--', 'Color', cISA, 'LineWidth', 1.5, ...
     'DisplayName', 'ISA');
hold on;

plot(P_corr(idx_z), h_km(idx_z), ...
     '-', 'Color', c1064, 'LineWidth', 2.0, ...
     'DisplayName', 'Corrected');

scatter(P_station, station_height_plot, ...
        34, cObs, 'filled', ...
        'MarkerEdgeColor', 'w', ...
        'DisplayName', 'Surface obs.');

xlabel('Pressure (hPa)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, 'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, 'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

set(ax2, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax2.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

% Panel label inside plot
text(0.04, 0.95, '(b)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top');

%% ============================================================
% Panel (c): Relative change in molecular extinction
% due to meteorological correction
%% ============================================================
%% ============================================================
% Panel (d): Relative uncertainty profile
% Recommended for Figure S1 if uncertainty is included
%% ============================================================

ax3 = nexttile;

num_scenarios = length(scenario_results);
h_s = h_sample(:) / 1000;  % [km a.s.l.]

zmax_plot = 2.5;
idx_s = h_s <= zmax_plot & isfinite(h_s);

lineStyles = {'-', '--', ':'};
lineWidths = [2.0, 2.0, 2.2];

cScenario = [
    0.10 0.10 0.10
    0.00 0.25 0.80
    0.80 0.10 0.10
];

hold on;

for ps = 1:num_scenarios

    m532  = scenario_results(ps).mean_extinction(:,1);
    s532  = scenario_results(ps).std_extinction(:,1);

    m1064 = scenario_results(ps).mean_extinction(:,2);
    s1064 = scenario_results(ps).std_extinction(:,2);

    rel532  = s532  ./ m532  * 100;  % [%]
    rel1064 = s1064 ./ m1064 * 100;  % [%]

    % Since relative uncertainty should be wavelength-independent,
    % use the average of 532 and 1064 nm.
    rel_mean = 0.5 * (rel532 + rel1064);

    plot(rel_mean(idx_s), h_s(idx_s), ...
         'LineStyle', lineStyles{ps}, ...
         'Color', cScenario(ps,:), ...
         'LineWidth', lineWidths(ps), ...
         'DisplayName', sprintf('\\DeltaP = \\pm%.1f hPa', ...
         scenario_results(ps).pressure_uncertainty / 100));
end

xlabel('Relative uncertainty (%)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

% x-axis limit
xmax = 0;
for ps = 1:num_scenarios
    m532  = scenario_results(ps).mean_extinction(:,1);
    s532  = scenario_results(ps).std_extinction(:,1);
    rel532 = s532 ./ m532 * 100;
    xmax = max([xmax; rel532(idx_s)], [], 'omitnan');
end

if ~isfinite(xmax) || xmax <= 0
    xmax = 1;
end

xlim([0 xmax * 1.15]);

set(ax3, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax3.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

text(0.04, 0.95, 'c)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

%% -----------------------------
% 3. Export
%% -----------------------------
exportgraphics(figS1, 'Figure_S1_meteorological_correction.pdf', ...
               'ContentType', 'vector');

exportgraphics(figS1, 'Figure_S1_meteorological_correction.png', ...
               'Resolution', 600);




%% ============================================================
% Supplementary Figure S2
% Monte Carlo uncertainty under three pressure-uncertainty scenarios
%
% (a) Relative uncertainty, 532 nm
% (b) Relative uncertainty, 1064 nm
% (c) 95% CI half-width, 532 nm
% (d) 95% CI half-width, 1064 nm
% ============================================================

%% -----------------------------
% 0. Basic checks
%% -----------------------------
num_scenarios = length(scenario_results);

if num_scenarios < 1
    error('scenario_results is empty. Run the Monte Carlo simulation first.');
end

h_s = h_sample(:) / 1000;  % [km a.s.l.]

zmax_plot = 2.5;
idx_z = h_s <= zmax_plot & isfinite(h_s);

%% -----------------------------
% 1. Unit harmonization
% Some MC functions return m^-1, while results.molecular.extinction_km is km^-1.
% This block determines the conversion factor using scenario 1 and 532 nm.
%% -----------------------------
m532_test = scenario_results(1).mean_extinction(:,1);
m532_test = m532_test(:);

alpha532_ref_km = interp1(results.molecular.heights_km(:), ...
                          results.molecular.extinction_km(:,1), ...
                          h_s, ...
                          'linear', 'extrap');

ratio_check = m532_test ./ alpha532_ref_km;
ratio_check = ratio_check(isfinite(ratio_check) & ratio_check > 0);

if isempty(ratio_check)
    warning('MC unit check failed. Assuming MC results are already in km^-1.');
    mc_to_km = 1;
else
    median_ratio = median(ratio_check);

    if median_ratio < 0.01
        mc_to_km = 1000;  % likely m^-1 to km^-1
    else
        mc_to_km = 1;     % already km^-1
    end

    fprintf('\n=== Supplementary Figure S2 unit check ===\n');
    fprintf('Median MC/reference ratio = %.3e\n', median_ratio);
    fprintf('Applied MC-to-km conversion factor = %.1f\n', mc_to_km);
end

%% -----------------------------
% 2. Prepare arrays
%% -----------------------------
rel_unc_532  = nan(length(h_s), num_scenarios);  % [%]
rel_unc_1064 = nan(length(h_s), num_scenarios);  % [%]

ci_hw_532  = nan(length(h_s), num_scenarios);    % [km^-1]
ci_hw_1064 = nan(length(h_s), num_scenarios);    % [km^-1]

pressure_unc_hPa = nan(num_scenarios, 1);

ci_factor = 1.96;

for ps = 1:num_scenarios

    pressure_unc_hPa(ps) = scenario_results(ps).pressure_uncertainty / 100;

    m532  = scenario_results(ps).mean_extinction(:,1) * mc_to_km;  % [km^-1]
    s532  = scenario_results(ps).std_extinction(:,1)  * mc_to_km;  % [km^-1]
    m1064 = scenario_results(ps).mean_extinction(:,2) * mc_to_km;  % [km^-1]
    s1064 = scenario_results(ps).std_extinction(:,2)  * mc_to_km;  % [km^-1]

    m532  = m532(:);
    s532  = s532(:);
    m1064 = m1064(:);
    s1064 = s1064(:);

    % 1-sigma relative uncertainty
    rel_unc_532(:,ps)  = s532  ./ m532  * 100;
    rel_unc_1064(:,ps) = s1064 ./ m1064 * 100;

    % 95% confidence interval half-width
    ci_hw_532(:,ps)  = ci_factor * s532;
    ci_hw_1064(:,ps) = ci_factor * s1064;
end

fprintf('\n=== Pressure uncertainty scenarios ===\n');
for ps = 1:num_scenarios
    fprintf('Scenario %d: ±%.2f hPa\n', ps, pressure_unc_hPa(ps));
end

%% -----------------------------
% 3. Scale CI half-width for readable axes
%% -----------------------------
ci_hw_532_scaled  = ci_hw_532  * 1e5;  % [10^-5 km^-1]
ci_hw_1064_scaled = ci_hw_1064 * 1e6;  % [10^-6 km^-1]

%% -----------------------------
% 4. Figure settings
%% -----------------------------
figS2 = figure('Units', 'centimeters', ...
               'Position', [2 2 18 14], ...
               'Color', 'w', ...
               'Renderer', 'painters');

tiledlayout(figS2, 2, 2, ...
            'TileSpacing', 'compact', ...
            'Padding', 'compact');

fontName  = 'Arial';
fontSize  = 8.5;
labelSize = 9.5;
panelSize = 10;

% Three visually distinct line styles
lineStyles = {'-', '--', ':'};
lineWidths = [2.0, 2.0, 2.2];

% Colors by scenario
cScenario = [
    0.10 0.10 0.10
    0.00 0.25 0.80
    0.80 0.10 0.10
];

legendLabels = cell(num_scenarios, 1);
for ps = 1:num_scenarios
    legendLabels{ps} = sprintf('\\DeltaP = \\pm%.1f hPa', pressure_unc_hPa(ps));
end

%% ============================================================
% Panel (a): Relative uncertainty, 532 nm
%% ============================================================
ax1 = nexttile;

hold on;
for ps = 1:num_scenarios
    plot(rel_unc_532(idx_z,ps), h_s(idx_z), ...
         'LineStyle', lineStyles{ps}, ...
         'Color', cScenario(ps,:), ...
         'LineWidth', lineWidths(ps), ...
         'DisplayName', legendLabels{ps});
end

xlabel('Relative uncertainty (%)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

xmax = max(rel_unc_532(idx_z,:), [], 'all', 'omitnan');
if ~isfinite(xmax) || xmax <= 0
    xmax = 1;
end
xlim([0 xmax * 1.15]);

set(ax1, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax1.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

text(0.04, 0.95, '(a)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

text(0.04, 0.86, '532 nm', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', 8.2, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

%% ============================================================
% Panel (b): Relative uncertainty, 1064 nm
%% ============================================================
ax2 = nexttile;

hold on;
for ps = 1:num_scenarios
    plot(rel_unc_1064(idx_z,ps), h_s(idx_z), ...
         'LineStyle', lineStyles{ps}, ...
         'Color', cScenario(ps,:), ...
         'LineWidth', lineWidths(ps), ...
         'DisplayName', legendLabels{ps});
end

xlabel('Relative uncertainty (%)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

xmax = max(rel_unc_1064(idx_z,:), [], 'all', 'omitnan');
if ~isfinite(xmax) || xmax <= 0
    xmax = 1;
end
xlim([0 xmax * 1.15]);

set(ax2, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax2.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

text(0.04, 0.95, '(b)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

text(0.04, 0.86, '1064 nm', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', 8.2, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

%% ============================================================
% Panel (c): 95% CI half-width, 532 nm
%% ============================================================
ax3 = nexttile;

hold on;
for ps = 1:num_scenarios
    plot(ci_hw_532_scaled(idx_z,ps), h_s(idx_z), ...
         'LineStyle', lineStyles{ps}, ...
         'Color', cScenario(ps,:), ...
         'LineWidth', lineWidths(ps), ...
         'DisplayName', legendLabels{ps});
end

xlabel('95% CI half-width (10^{-5} km^{-1})', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

xmax = max(ci_hw_532_scaled(idx_z,:), [], 'all', 'omitnan');
if ~isfinite(xmax) || xmax <= 0
    xmax = 1;
end
xlim([0 xmax * 1.15]);

set(ax3, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax3.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

text(0.04, 0.95, '(c)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

text(0.04, 0.86, '532 nm', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', 8.2, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

%% ============================================================
% Panel (d): 95% CI half-width, 1064 nm
%% ============================================================
ax4 = nexttile;

hold on;
for ps = 1:num_scenarios
    plot(ci_hw_1064_scaled(idx_z,ps), h_s(idx_z), ...
         'LineStyle', lineStyles{ps}, ...
         'Color', cScenario(ps,:), ...
         'LineWidth', lineWidths(ps), ...
         'DisplayName', legendLabels{ps});
end

xlabel('95% CI half-width (10^{-6} km^{-1})', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylabel('Altitude (km a.s.l.)', ...
       'FontName', fontName, ...
       'FontSize', labelSize, ...
       'FontWeight', 'bold');

ylim([0 zmax_plot]);
yticks(0:0.5:zmax_plot);

xmax = max(ci_hw_1064_scaled(idx_z,:), [], 'all', 'omitnan');
if ~isfinite(xmax) || xmax <= 0
    xmax = 1;
end
xlim([0 xmax * 1.15]);

set(ax4, ...
    'FontName', fontName, ...
    'FontSize', fontSize, ...
    'LineWidth', 0.8, ...
    'TickDir', 'out', ...
    'Box', 'on', ...
    'Layer', 'top');

grid on;
ax4.GridAlpha = 0.15;

legend('Location', 'northeast', ...
       'FontName', fontName, ...
       'FontSize', 7.2, ...
       'Box', 'off');

text(0.04, 0.95, '(d)', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', panelSize, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

text(0.04, 0.86, '1064 nm', ...
     'Units', 'normalized', ...
     'FontName', fontName, ...
     'FontSize', 8.2, ...
     'FontWeight', 'bold', ...
     'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', ...
     'Margin', 1);

%% -----------------------------
% 5. Export
%% -----------------------------
set(figS2, 'PaperPositionMode', 'auto');
drawnow;

exportgraphics(figS2, 'Figure_S2_MC_uncertainty_all_scenarios.pdf', ...
               'ContentType', 'vector');

exportgraphics(figS2, 'Figure_S2_MC_uncertainty_all_scenarios.png', ...
               'Resolution', 600);

fprintf('Figure S2 saved: Figure_S2_MC_uncertainty_all_scenarios.pdf / .png\n');
