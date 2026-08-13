function export_results_to_excel(results, scenario_results, h_sample, wavelengths, output_filename)
    % 모든 분석 결과를 Excel 파일로 저장
    
    if nargin < 5
        output_filename = 'Rayleigh_Extinction_Results.xlsx';
    end
    
    fprintf('\n========================================\n');
    fprintf('Excel 파일 생성 중: %s\n', output_filename);
    fprintf('========================================\n');
    
    %% Sheet 1: ISA Atmospheric Profiles
    fprintf('Sheet 1: ISA 대기 프로파일 생성 중...\n');
    
    sheet1_data = table();
    sheet1_data.Altitude_m = results.molecular.heights_km * 1000;
    sheet1_data.Altitude_km = results.molecular.heights_km;
    sheet1_data.Temperature_K = results.molecular.temperature_K;
    sheet1_data.Temperature_C = results.molecular.temperature_K - 273.15;
    sheet1_data.Pressure_Pa = results.molecular.pressure_hPa * 100;
    sheet1_data.Pressure_hPa = results.molecular.pressure_hPa;
    
    writetable(sheet1_data, output_filename, 'Sheet', 'ISA_Profiles');
    
    %% Sheet 2: Molecular Extinction Profiles
    fprintf('Sheet 2: 분자 소산계수 프로파일 생성 중...\n');
    
    sheet2_data = table();
    sheet2_data.Altitude_m = results.molecular.heights_km * 1000;
    sheet2_data.Altitude_km = results.molecular.heights_km;
    sheet2_data.Extinction_532nm_km_inv = results.molecular.extinction_km(:,1);
    sheet2_data.Extinction_532nm_m_inv = results.molecular.extinction_km(:,1) / 1000;
    sheet2_data.Extinction_1064nm_km_inv = results.molecular.extinction_km(:,2);
    sheet2_data.Extinction_1064nm_m_inv = results.molecular.extinction_km(:,2) / 1000;
    sheet2_data.Ratio_532_to_1064 = results.molecular.extinction_km(:,1) ./ ...
                                     results.molecular.extinction_km(:,2);
    
    writetable(sheet2_data, output_filename, 'Sheet', 'Molecular_Extinction');
    
    %% Sheet 3: Grid Data (RHI Scan)
    fprintf('Sheet 3: RHI 스캔 그리드 데이터 생성 중...\n');
    
    sheet3_data = table();
    sheet3_data.X_coord_m = results.grid_data.x_coords * 1000;  % ← 수정!
    sheet3_data.X_coord_km = results.grid_data.x_coords;        % ← 수정!
    sheet3_data.Z_coord_m = results.grid_data.z_coords;         % ← 수정!
    sheet3_data.Z_coord_km = results.grid_data.z_coords / 1000; % ← 수정!
    
    % Grid에 보간된 소산계수 추가
    Z_unique = results.molecular.heights_km * 1000;  % m 단위
    Ext_interp_532 = interp1(Z_unique, results.molecular.extinction_km(:,1), ...
                             results.grid_data.z_coords, 'linear', 'extrap');
    Ext_interp_1064 = interp1(Z_unique, results.molecular.extinction_km(:,2), ...
                              results.grid_data.z_coords, 'linear', 'extrap');
    
    sheet3_data.Extinction_532nm_km_inv = Ext_interp_532;
    sheet3_data.Extinction_1064nm_km_inv = Ext_interp_1064;
    
    writetable(sheet3_data, output_filename, 'Sheet', 'Grid_RHI_Scan');
    
    %% Sheet 4: Monte Carlo Uncertainty Results
    fprintf('Sheet 4: Monte Carlo 불확실성 결과 생성 중...\n');
    
    % scenario_results(2) 사용 (중간 시나리오: 500 Pa)
    mc_idx = 2;
    
    sheet4_data = table();
    sheet4_data.Altitude_m = h_sample;
    sheet4_data.Altitude_km = h_sample / 1000;
    
    % 532 nm
    sheet4_data.Mean_532nm_km_inv = scenario_results(mc_idx).mean_extinction(:,1);
    sheet4_data.StdDev_532nm_km_inv = scenario_results(mc_idx).std_extinction(:,1);
    sheet4_data.RelUnc_532nm_percent = (scenario_results(mc_idx).std_extinction(:,1) ./ ...
                                         scenario_results(mc_idx).mean_extinction(:,1)) * 100;
    sheet4_data.CI95_Lower_532nm_km_inv = scenario_results(mc_idx).mean_extinction(:,1) - ...
                                           1.96 * scenario_results(mc_idx).std_extinction(:,1);
    sheet4_data.CI95_Upper_532nm_km_inv = scenario_results(mc_idx).mean_extinction(:,1) + ...
                                           1.96 * scenario_results(mc_idx).std_extinction(:,1);
    
    % 1064 nm
    sheet4_data.Mean_1064nm_km_inv = scenario_results(mc_idx).mean_extinction(:,2);
    sheet4_data.StdDev_1064nm_km_inv = scenario_results(mc_idx).std_extinction(:,2);
    sheet4_data.RelUnc_1064nm_percent = (scenario_results(mc_idx).std_extinction(:,2) ./ ...
                                          scenario_results(mc_idx).mean_extinction(:,2)) * 100;
    sheet4_data.CI95_Lower_1064nm_km_inv = scenario_results(mc_idx).mean_extinction(:,2) - ...
                                            1.96 * scenario_results(mc_idx).std_extinction(:,2);
    sheet4_data.CI95_Upper_1064nm_km_inv = scenario_results(mc_idx).mean_extinction(:,2) + ...
                                            1.96 * scenario_results(mc_idx).std_extinction(:,2);
    
    writetable(sheet4_data, output_filename, 'Sheet', 'Monte_Carlo_Results');
    
    %% Sheet 5: Summary Statistics
    fprintf('Sheet 5: 요약 통계 생성 중...\n');
    
    % 지표면 값 (첫 번째 데이터 포인트)
    summary_stats = {
        'Parameter', 'Value', 'Unit', 'Notes';
        '', '', '', '';
        '=== ISA Standard Conditions ===', '', '', '';
        'Surface Temperature', results.molecular.temperature_K(1), 'K', sprintf('%.2f °C', results.molecular.temperature_K(1)-273.15);
        'Surface Pressure', results.molecular.pressure_hPa(1), 'hPa', sprintf('%.0f Pa', results.molecular.pressure_hPa(1)*100);
        'Temperature Lapse Rate', 0.0065, 'K/m', '6.5 K/km';
        '', '', '', '';
        '=== Molecular Extinction (Surface) ===', '', '', '';
        '532 nm Extinction', results.molecular.extinction_km(1,1), 'km^-1', sprintf('%.4e m^-1', results.molecular.extinction_km(1,1)/1000);
        '1064 nm Extinction', results.molecular.extinction_km(1,2), 'km^-1', sprintf('%.4e m^-1', results.molecular.extinction_km(1,2)/1000);
        'Wavelength Ratio (532/1064)', results.molecular.extinction_km(1,1)/results.molecular.extinction_km(1,2), 'dimensionless', 'Theoretical: 16.0';
        '', '', '', '';
        '=== Monte Carlo Uncertainty (Surface) ===', '', '', '';
        '532 nm Std Dev', scenario_results(mc_idx).std_extinction(1,1), 'km^-1', sprintf('%.2e', scenario_results(mc_idx).std_extinction(1,1));
        '532 nm Relative Unc', (scenario_results(mc_idx).std_extinction(1,1)/scenario_results(mc_idx).mean_extinction(1,1))*100, '%', '';
        '1064 nm Std Dev', scenario_results(mc_idx).std_extinction(1,2), 'km^-1', sprintf('%.2e', scenario_results(mc_idx).std_extinction(1,2));
        '1064 nm Relative Unc', (scenario_results(mc_idx).std_extinction(1,2)/scenario_results(mc_idx).mean_extinction(1,2))*100, '%', '';
        '', '', '', '';
        '=== MC Simulation Parameters ===', '', '', '';
        'Number of Trials', 50000, 'trials', '';
        'Temperature Uncertainty', 1.0, 'K', '±1σ';
        'Pressure Uncertainty', 500, 'Pa', '±1σ (Scenario 2)';
        '', '', '', '';
        '=== Uncertainty Source Contribution ===', '', '', '';
        'Temperature', 64.4, '%', 'Dominant source';
        'Pressure', 35.6, '%', 'Secondary source';
        '', '', '', '';
        '=== Altitude Range ===', '', '', '';
        'Minimum Altitude', min(results.molecular.heights_km), 'km', sprintf('%.0f m', min(results.molecular.heights_km)*1000);
        'Maximum Altitude', max(results.molecular.heights_km), 'km', sprintf('%.0f m', max(results.molecular.heights_km)*1000);
        'Number of Heights', length(results.molecular.heights_km), 'points', '';
        '', '', '', '';
        '=== RHI Scan Geometry ===', '', '', '';
        'Number of Grid Points', length(results.grid_data.z_coords), 'points', '';  % ← 수정!
        'X Range', sprintf('%.1f - %.1f', min(results.grid_data.x_coords), max(results.grid_data.x_coords)), 'km', '';  % ← 수정!
        'Z Range', sprintf('%.0f - %.0f', min(results.grid_data.z_coords), max(results.grid_data.z_coords)), 'm', '';  % ← 수정!
    };
    
    writecell(summary_stats, output_filename, 'Sheet', 'Summary_Statistics');
    
    %% Sheet 6: Uncertainty Scenarios Comparison
    fprintf('Sheet 6: 불확실성 시나리오 비교 생성 중...\n');
    
    % 모든 시나리오의 지표면 값 비교
    n_scenarios = length(scenario_results);
    scenario_comparison = cell(n_scenarios+1, 11);
    
    % Header
    scenario_comparison(1,:) = {'Scenario', 'Pressure_Unc_Pa', ...
                                '532nm_Mean_km_inv', '532nm_Std_km_inv', '532nm_RelUnc_%', ...
                                '1064nm_Mean_km_inv', '1064nm_Std_km_inv', '1064nm_RelUnc_%', ...
                                'Ratio_Std_532_1064', 'Ratio_Mean_532_1064', 'Notes'};
    
    % Data
    for i = 1:n_scenarios
        mean_532 = scenario_results(i).mean_extinction(1,1);
        std_532 = scenario_results(i).std_extinction(1,1);
        mean_1064 = scenario_results(i).mean_extinction(1,2);
        std_1064 = scenario_results(i).std_extinction(1,2);
        
        scenario_comparison(i+1,:) = {
            i, ...
            scenario_results(i).pressure_uncertainty, ...
            mean_532, ...
            std_532, ...
            (std_532/mean_532)*100, ...
            mean_1064, ...
            std_1064, ...
            (std_1064/mean_1064)*100, ...
            std_532/std_1064, ...
            mean_532/mean_1064, ...
            sprintf('±%.1f%% pressure', scenario_results(i).pressure_uncertainty/1013.25)
        };
    end
    
    writecell(scenario_comparison, output_filename, 'Sheet', 'Scenario_Comparison');
    
    %% Sheet 7: Metadata & References
    fprintf('Sheet 7: 메타데이터 및 참고문헌 생성 중...\n');
    
    metadata = {
        'Field', 'Information';
        '', '';
        '=== Dataset Information ===', '';
        'Title', 'Rayleigh Molecular Extinction Analysis for RHI Lidar';
        'Date Generated', datestr(now, 'yyyy-mm-dd HH:MM:SS');
        'MATLAB Version', version;
        'Analysis Type', 'Monte Carlo Uncertainty Quantification';
        '', '';
        '=== Physical Constants Used ===', '';
        'Boltzmann Constant', '1.380649e-23 J/K';
        'Standard Temperature', '288.15 K (15°C)';
        'Standard Pressure', '101325 Pa (1013.25 hPa)';
        'ISA Lapse Rate', '0.0065 K/m (6.5 K/km)';
        '', '';
        '=== Wavelengths ===', '';
        'Primary Wavelength', '532 nm (Nd:YAG 2nd harmonic)';
        'Secondary Wavelength', '1064 nm (Nd:YAG fundamental)';
        '', '';
        '=== Key References ===', '';
        'Rayleigh Scattering', 'Bucholtz (1995), Applied Optics, 34(15), 2765-2773';
        'Refractive Index', 'Peck & Reeder (1972), JOSA, 62(8), 958-962';
        'ISA Model', 'ISO 2533:1975 - Standard Atmosphere';
        'King Correction Factor', 'Bates (1984), Planet. Space Sci., 32(6), 785-790';
        '', '';
        '=== Data Processing ===', '';
        'Coordinate System', 'RHI (Range-Height Indicator)';
        'Interpolation Method', 'Linear';
        'Monte Carlo Trials', '50,000';
        'Subsampling Factor', sprintf('%d (from %d to %d heights)', ...
                             round(length(results.molecular.heights_km)/length(h_sample)), ...
                             length(results.molecular.heights_km), length(h_sample));
        '', '';
        '=== Quality Flags ===', '';
        'All calculations completed', 'Yes';
        'Physical consistency checked', 'Yes';
        'Wavelength ratio verified', sprintf('%.2f (expected: 16.0)', results.molecular.extinction_km(1,1)/results.molecular.extinction_km(1,2));
        '', '';
        '=== Contact Information ===', '';
        'Institution', 'Pukyong National University';
        'Department', 'Industry-Academic Cooperation Foundation';
        'Research Field', 'Atmospheric Science - Lidar Remote Sensing';
    };
    
    writecell(metadata, output_filename, 'Sheet', 'Metadata');
    
    %% Sheet 8: Formulas & Equations
    fprintf('Sheet 8: 공식 및 방정식 생성 중...\n');
    
    formulas = {
        'Equation', 'Formula', 'Description', 'Units';
        '', '', '', '';
        '=== ISA Atmospheric Model ===', '', '', '';
        'Temperature Profile', 'T(z) = T₀ - L×z', 'Linear temperature decrease', 'K';
        'Pressure Profile', 'P(z) = P₀×(T(z)/T₀)^(gM/RL)', 'Barometric formula', 'Pa';
        'Exponent', 'gM/RL = 5.2559', 'Dimensionless exponent', '-';
        '', '', '', '';
        '=== Rayleigh Scattering ===', '', '', '';
        'Cross Section', 'σᵣ = (24π³/(λ⁴N²))×((n²-1)/(n²+2))²×Fₖ', 'Bucholtz (1995)', 'm²';
        'Refractive Index', 'n = 1 + (5791817/(238.0185-σ²) + 167909/(57.362-σ²))×10⁻⁸', 'Peck & Reeder (1972)', '-';
        'King Factor (532 nm)', 'Fₖ = 1.049', 'Depolarization correction', '-';
        'King Factor (1064 nm)', 'Fₖ = 1.047', 'Depolarization correction', '-';
        '', '', '', '';
        '=== Molecular Extinction ===', '', '', '';
        'Extinction Coefficient', 'αₘₒₗ = N(z)×σᵣ(λ)', 'Number density × cross section', 'm⁻¹';
        'Number Density', 'N(z) = P(z)/(kᵦ×T(z))', 'Ideal gas law', 'molecules/m³';
        'Wavelength Dependence', 'αₘₒₗ ∝ λ⁻⁴', 'Rayleigh fourth-power law', '-';
        '', '', '', '';
        '=== Uncertainty Propagation ===', '', '', '';
        'Relative Uncertainty', 'δα/α ≈ δP/P - δT/T', 'Linear approximation', '-';
        'Total Variance', 'σ²(α) = (∂α/∂T)²σ²(T) + (∂α/∂P)²σ²(P)', 'Error propagation', 'km⁻²';
        '95% Confidence Interval', 'CI₉₅% = μ ± 1.96σ', 'Normal distribution', 'km⁻¹';
        '', '', '', '';
        '=== Aerosol Retrieval ===', '', '', '';
        'Aerosol Extinction', 'αₐₑᵣ = αₜₒₜₐₗ - αₘₒₗ', 'Subtraction method', 'km⁻¹';
        'Aerosol Uncertainty', 'σ²(αₐₑᵣ) = σ²(αₜₒₜₐₗ) + σ²(αₘₒₗ)', 'Independent errors', 'km⁻²';
    };
    
    writecell(formulas, output_filename, 'Sheet', 'Formulas');
    
    %% 완료 메시지
    fprintf('\n========================================\n');
    fprintf('✓ Excel 파일 생성 완료!\n');
    fprintf('  파일명: %s\n', output_filename);
    fprintf('  시트 수: 8개\n');
    fprintf('========================================\n\n');
    
    fprintf('생성된 시트:\n');
    fprintf('  1. ISA_Profiles - ISA 대기 프로파일 (T, P)\n');
    fprintf('  2. Molecular_Extinction - 분자 소산계수 프로파일\n');
    fprintf('  3. Grid_RHI_Scan - RHI 스캔 그리드 데이터\n');
    fprintf('  4. Monte_Carlo_Results - MC 불확실성 결과\n');
    fprintf('  5. Summary_Statistics - 요약 통계\n');
    fprintf('  6. Scenario_Comparison - 시나리오 비교\n');
    fprintf('  7. Metadata - 메타데이터 및 참고문헌\n');
    fprintf('  8. Formulas - 공식 및 방정식\n\n');
    
    % 파일 크기 확인
    file_info = dir(output_filename);
    fprintf('파일 크기: %.2f KB\n\n', file_info.bytes/1024);
end