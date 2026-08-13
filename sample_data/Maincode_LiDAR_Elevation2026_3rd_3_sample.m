%% ========================================================================
%% Klett 역산 - 두 채널 r_ref 통일 (AE 연속성 확보)
%% 핵심 변경: scale factor를 채널별 독립 → 공통값(기하평균)으로 통일
%%
%% SAMPLE-DATA COPY: paths and indices below have been edited to run against
%% sample_data/ (one real scan + synthetic ERA5/ASOS) instead of the full,
%% unpublished processing pipeline. See sample_data/README_sample_data.md.
%% Run generate_sample_data.m once first to produce the three .mat files below.
%% ========================================================================
load('processed_results_sample.mat');
load('DetectResult_sample.mat');
load('era5_sample.mat');   % supplies era5_time, era5_blh, era5_cbh (not loaded by the original script)

r_width  = 250;
AE_K     = 0.7;
avnumber = 3;

%% ── ISA 분자 소산계수 프로파일 ───────────────────────────────────────────
z_mol_vec = (0:10:10000)';
T0=288.15; P0=101325; L=6.5e-3; g=9.80665; M=0.0289644; R=8.314462;
T_mol = T0 - L*z_mol_vec;
P_mol = P0 .* (T_mol/T0).^(g*M/(R*L));
N_mol = P_mol ./ (1.380649e-23 .* T_mol);

n_532  = 1 + 2.72643e-4*(1 + 0.0140/(532e-3)^2);
n_1064 = 1 + 2.72643e-4*(1 + 0.0140/(1064e-3)^2);
sigma_532  = (24*pi^3*(n_532^2-1)^2*1.049)  / ((2.547e25)^2*(532e-9)^4*(n_532^2+2)^2);
sigma_1064 = (24*pi^3*(n_1064^2-1)^2*1.047) / ((2.547e25)^2*(1064e-9)^4*(n_1064^2+2)^2);

alpha_mol_532_vec  = N_mol .* sigma_532  * 1e3;
alpha_mol_1064_vec = N_mol .* sigma_1064 * 1e3;

fprintf('α_mol @ 0m: 532=%.4e  1064=%.4e km^-1\n', ...
    alpha_mol_532_vec(1), alpha_mol_1064_vec(1));

%% ── 파라미터 ─────────────────────────────────────────────────────────────
r_ref_simple     = 5000;
r_ref_upper      = 9500;
r_ref_upper_c2   = 11000;
r_ref_offset_pbl = 500;
r_ref_offset_c2  = 200;
sm_half          = 10;
r_ref_min_m      = 1200;

%% ── 결과 초기화 ──────────────────────────────────────────────────────────
ExtCoeff1064_new    = cell(numSets, 1);
ExtCoeff532_new     = cell(numSets, 1);
ExtCoeffref1064_new = cell(numSets, 1);
ExtCoeffref532_new  = cell(numSets, 1);

%% ── 메인 루프 ────────────────────────────────────────────────────────────
tic;
for i = 1:numSets

    Movmean_A = MovmeanCellA{i};
    RCS_A     = RCSCellA{i};
    Movmean_B = MovmeanCellB{i};
    RCS_B     = RCSCellB{i};

    % near-range NaN 마스킹
    mask_bin1 = Distance <= 1000;
    mask_bin2 = Distance <= 700;
    RCS_A(mask_bin1,:) = NaN; RCS_B(mask_bin2,:) = NaN;
    Movmean_A(mask_bin1,:) = NaN; Movmean_B(mask_bin2,:) = NaN;

    n_dist     = size(RCS_A, 1);
    n_ang      = length(eleAngle);
    ref_simple = min(fix(r_ref_simple   / res), n_dist-1);
    ref_upper  = min(fix(r_ref_upper    / res), n_dist-1);
    ref_upper_c2 = min(fix(r_ref_upper_c2 / res), n_dist-1);
    min_bin    = 3;
    Ref_min_bin = fix(r_ref_min_m / res);

    ExtCoeff_1064 = NaN(n_dist, n_ang);
    ExtCoeff_532  = NaN(n_dist, n_ang);
    RefAlpha_1064 = NaN(1, n_ang);
    RefAlpha_532  = NaN(1, n_ang);

    if ~isempty(DetectResult) && i <= length(DetectResult) && ...
       isfield(DetectResult,'h_top_m') && ~isnan(DetectResult(i).h_top_m)
        h_top_m    = DetectResult(i).h_top_m;
        layer_type = DetectResult(i).type;
    else
        h_top_m    = 2000;
        layer_type = 'PBL';
    end

    if isfield(DetectResult,'cloud2_h_m')
        cloud2_h = DetectResult(i).cloud2_h_m;
    else
        cloud2_h = NaN;
    end

    %% ── 고각별 역산 ──────────────────────────────────────────────────────
    for ai = 1:n_ang
        theta = eleAngle(ai);
        if sind(theta) <= 0; continue; end

        mm_A_col  = Movmean_A(:, ai);
        rcs_A_col = RCS_A(:, ai);
        mm_B_col  = Movmean_B(:, ai);
        rcs_B_col = RCS_B(:, ai);

        ec_1064_combined = NaN(n_dist, 1);
        ec_532_combined  = NaN(n_dist, 1);
        ra_1064 = NaN;
        ra_532  = NaN;

        if strcmp(layer_type, 'PBL')
            %% ── PBL ─────────────────────────────────────────────────────
            r_to_htop_m   = (h_top_m - obs_alt_m) / sind(theta);
            r_ref_ang_m   = max(res * min_bin, r_to_htop_m - r_ref_offset_pbl);
            Ref_Index_dyn = max(min_bin, fix(r_ref_ang_m / res));
            Ref_Index_dyn = min(Ref_Index_dyn, ref_upper - min_bin);

            beam_reaches_htop = (r_to_htop_m  <= ref_upper * res) && ...
                                 (Ref_Index_dyn >= Ref_min_bin)     && ...
                                 (Ref_Index_dyn <  ref_simple - 10);

            if ~beam_reaches_htop
                %% 분기 1: 단순 역산
                try
                    [~, ec_1064, ra_1064] = ECelevations(r_width, res, 1, ...
                        ref_simple, AE_K, mm_A_col, rcs_A_col);
                    [~, ec_532,  ra_532]  = ECelevations(r_width, res, 1, ...
                        ref_simple, AE_K, mm_B_col, rcs_B_col);
                    n_v = min([length(ec_1064), ref_simple, n_dist]);
                    ec_1064_combined(1:n_v) = ec_1064(1:n_v);
                    ec_532_combined(1:n_v)  = ec_532(1:n_v);
                catch ME
                    warning('Cell %d 고각%.1f° PBL(단순): %s', i, theta, ME.message);
                end
                ec_1064_combined((ref_simple+1):n_dist) = NaN;
                ec_532_combined((ref_simple+1):n_dist)  = NaN;

            else
                %% 분기 2: split-section
                try
                    [~, ec_1064_full, ra_1064] = ECelevations(r_width, res, 1, ...
                        ref_simple, AE_K, mm_A_col, rcs_A_col);
                    [~, ec_532_full,  ra_532]  = ECelevations(r_width, res, 1, ...
                        ref_simple, AE_K, mm_B_col, rcs_B_col);
                catch ME
                    warning('Cell %d 고각%.1f° PBL(full): %s', i, theta, ME.message);
                    ec_1064_full = NaN(ref_simple, 1);
                    ec_532_full  = NaN(ref_simple, 1);
                end

                n_low = min(length(ec_1064_full), Ref_Index_dyn);
                ec_1064_combined(1:n_low) = ec_1064_full(1:n_low);
                ec_532_combined(1:n_low)  = ec_532_full(1:n_low);

                % 상위 구간 역산
                h_ref_upper    = min(ref_upper * res * sind(theta) + obs_alt_m, 9500);
                a_mol_1064_ref = interp1(z_mol_vec, alpha_mol_1064_vec, h_ref_upper, 'linear','extrap');
                a_mol_532_ref  = interp1(z_mol_vec, alpha_mol_532_vec,  h_ref_upper, 'linear','extrap');

                try
                    [~, ec_1064_up, ~] = ECelevations_upper(res, 1, Ref_Index_dyn, ...
                        ref_upper, AE_K, rcs_A_col, a_mol_1064_ref);
                    [~, ec_532_up,  ~] = ECelevations_upper(res, 1, Ref_Index_dyn, ...
                        ref_upper, AE_K, rcs_B_col, a_mol_532_ref);
                catch ME
                    warning('Cell %d 고각%.1f° PBL(상위): %s', i, theta, ME.message);
                    n_up_len   = ref_upper - Ref_Index_dyn + 1;
                    ec_1064_up = NaN(n_up_len, 1);
                    ec_532_up  = NaN(n_up_len, 1);
                end

                idx_up = (Ref_Index_dyn + 1) : ref_upper;
                n_up   = length(idx_up);
                if n_up > 0 && length(ec_1064_up) >= n_up + 1
                    ec_1064_combined(idx_up) = ec_1064_up(2:n_up+1);
                    ec_532_combined(idx_up)  = ec_532_up(2:n_up+1);
                end

                %% ★ 핵심 수정: 공통 scale factor (기하평균) ─────────────
                w       = sm_half;
                low_win = max(1, Ref_Index_dyn - w) : Ref_Index_dyn;
                up_win  = 1 : min(w + 1, length(ec_1064_up));

                v_low_1064 = nanmean(ec_1064_combined(low_win));
                v_up_1064  = nanmean(ec_1064_up(up_win));
                v_low_532  = nanmean(ec_532_combined(low_win));
                v_up_532   = nanmean(ec_532_up(up_win));

                % 채널별 scale factor 계산
                scale_1064 = 1; scale_532 = 1;
                if isfinite(v_low_1064)&&v_low_1064>0&&isfinite(v_up_1064)&&v_up_1064>0
                    scale_1064 = max(0.1, min(v_low_1064/v_up_1064, 10));
                end
                if isfinite(v_low_532)&&v_low_532>0&&isfinite(v_up_532)&&v_up_532>0
                    scale_532 = max(0.1, min(v_low_532/v_up_532, 10));
                end

                % ★ AE 연속성 확보: 공통 scale factor = 기하평균
                %   → 두 채널이 같은 비율로 스케일링되어 AE 연속성 유지
                scale_common = sqrt(scale_1064 * scale_532);
                scale_1064   = scale_common;
                scale_532    = scale_common;

                if n_up > 0 && length(ec_1064_up) >= n_up + 1
                    ec_1064_combined(idx_up) = ec_1064_up(2:n_up+1) .* scale_1064;
                    ec_532_combined(idx_up)  = ec_532_up(2:n_up+1)  .* scale_532;
                end

                % 스무딩 Step1: junction
                sm_s = max(1, Ref_Index_dyn - sm_half);
                sm_e = min(n_dist, Ref_Index_dyn + sm_half);
                if sm_e - sm_s >= 2
                    ec_1064_combined(sm_s:sm_e) = movmean(ec_1064_combined(sm_s:sm_e), sm_e-sm_s+1, 'omitnan');
                    ec_532_combined(sm_s:sm_e)  = movmean(ec_532_combined(sm_s:sm_e),  sm_e-sm_s+1, 'omitnan');
                end

                % 스무딩 Step2: h_top
                r_htop_m  = (h_top_m - obs_alt_m) / sind(theta);
                idx_htop  = max(1, min(fix(r_htop_m / res), n_dist));
                sm_s2 = max(1, idx_htop - sm_half);
                sm_e2 = min(n_dist, idx_htop + sm_half);
                if sm_e2 - sm_s2 >= 2
                    ec_1064_combined(sm_s2:sm_e2) = movmean(ec_1064_combined(sm_s2:sm_e2), sm_e2-sm_s2+1, 'omitnan');
                    ec_532_combined(sm_s2:sm_e2)  = movmean(ec_532_combined(sm_s2:sm_e2),  sm_e2-sm_s2+1, 'omitnan');
                end

                % ref_upper 이상: α_mol
                for k = (ref_upper+1):n_dist
                    z_k = max(0, min(k*res*sind(theta)+obs_alt_m, 9500));
                    ec_1064_combined(k) = interp1(z_mol_vec, alpha_mol_1064_vec, z_k, 'linear','extrap');
                    ec_532_combined(k)  = interp1(z_mol_vec, alpha_mol_532_vec,  z_k, 'linear','extrap');
                end
            end

        else
            %% ── Cloud ────────────────────────────────────────────────────
            try
                [~, ec_1064, ra_1064] = ECelevations(r_width, res, 1, ...
                    ref_simple, AE_K, mm_A_col, rcs_A_col);
                [~, ec_532,  ra_532]  = ECelevations(r_width, res, 1, ...
                    ref_simple, AE_K, mm_B_col, rcs_B_col);
                n_v = min([length(ec_1064), ref_simple, n_dist]);
                ec_1064_combined(1:n_v) = ec_1064(1:n_v);
                ec_532_combined(1:n_v)  = ec_532(1:n_v);
            catch ME
                warning('Cell %d 고각%.1f° Cloud(단순): %s', i, theta, ME.message);
                n_v = 0;
            end

            trim_bins  = 50;
            trim_start = max(1, n_v - trim_bins);
            ec_1064_combined(trim_start:n_dist) = NaN;
            ec_532_combined(trim_start:n_dist)  = NaN;

            %% cloud2 위 PBL 역산
            if ~isnan(cloud2_h)
                r_c2_htop  = (cloud2_h - obs_alt_m) / sind(theta);
                r_c2_ref   = max(res * min_bin, r_c2_htop - r_ref_offset_c2);
                Ref_c2_dyn = max(min_bin, fix(r_c2_ref / res));
                Ref_c2_dyn = min(Ref_c2_dyn, ref_upper_c2 - min_bin);

                beam_c2 = (r_c2_htop <= ref_upper_c2 * res) && ...
                           (Ref_c2_dyn >= Ref_min_bin)       && ...
                           (Ref_c2_dyn <  ref_upper_c2 - min_bin);

                if beam_c2
                    try
                        [~, ec_1064_c2full, ~] = ECelevations(r_width, res, 1, ...
                            ref_simple, AE_K, mm_A_col, rcs_A_col);
                        [~, ec_532_c2full,  ~] = ECelevations(r_width, res, 1, ...
                            ref_simple, AE_K, mm_B_col, rcs_B_col);
                        n_c2low = min([length(ec_1064_c2full), Ref_c2_dyn, n_dist]);
                        ec_1064_combined(1:n_c2low) = ec_1064_c2full(1:n_c2low);
                        ec_532_combined(1:n_c2low)  = ec_532_c2full(1:n_c2low);
                    catch ME
                        warning('Cell %d 고각%.1f° cloud2(하위): %s', i, theta, ME.message);
                    end

                    h_ref_c2      = min(ref_upper_c2 * res * sind(theta) + obs_alt_m, 11000);
                    a_mol_1064_c2 = interp1(z_mol_vec, alpha_mol_1064_vec, h_ref_c2, 'linear','extrap');
                    a_mol_532_c2  = interp1(z_mol_vec, alpha_mol_532_vec,  h_ref_c2, 'linear','extrap');

                    try
                        [~, ec_1064_c2up, ~] = ECelevations_upper(res, 1, Ref_c2_dyn, ...
                            ref_upper_c2, AE_K, rcs_A_col, a_mol_1064_c2);
                        [~, ec_532_c2up,  ~] = ECelevations_upper(res, 1, Ref_c2_dyn, ...
                            ref_upper_c2, AE_K, rcs_B_col, a_mol_532_c2);
                    catch ME
                        warning('Cell %d 고각%.1f° cloud2(상위): %s', i, theta, ME.message);
                        n_len = ref_upper_c2 - Ref_c2_dyn + 1;
                        ec_1064_c2up = NaN(n_len, 1);
                        ec_532_c2up  = NaN(n_len, 1);
                    end

                    idx_c2up = (Ref_c2_dyn+1):ref_upper_c2;
                    n_c2up   = length(idx_c2up);
                    if n_c2up > 0 && length(ec_1064_c2up) >= n_c2up + 1
                        ec_1064_combined(idx_c2up) = ec_1064_c2up(2:n_c2up+1);
                        ec_532_combined(idx_c2up)  = ec_532_c2up(2:n_c2up+1);
                    end

                    %% ★ cloud2 공통 scale factor (기하평균) ──────────────
                    w       = sm_half;
                    low_c2  = max(1, Ref_c2_dyn - w) : Ref_c2_dyn;
                    up_c2   = 1 : min(w+1, length(ec_1064_c2up));

                    vl_1064 = nanmean(ec_1064_combined(low_c2));
                    vu_1064 = nanmean(ec_1064_c2up(up_c2));
                    vl_532  = nanmean(ec_532_combined(low_c2));
                    vu_532  = nanmean(ec_532_c2up(up_c2));

                    sc_1064 = 1; sc_532 = 1;
                    if isfinite(vl_1064)&&vl_1064>0&&isfinite(vu_1064)&&vu_1064>0
                        sc_1064 = max(0.1, min(vl_1064/vu_1064, 10));
                    end
                    if isfinite(vl_532)&&vl_532>0&&isfinite(vu_532)&&vu_532>0
                        sc_532 = max(0.1, min(vl_532/vu_532, 10));
                    end

                    % ★ 공통 scale factor 적용
                    sc_common = sqrt(sc_1064 * sc_532);
                    sc_1064   = sc_common;
                    sc_532    = sc_common;

                    if n_c2up > 0 && length(ec_1064_c2up) >= n_c2up + 1
                        ec_1064_combined(idx_c2up) = ec_1064_c2up(2:n_c2up+1) .* sc_1064;
                        ec_532_combined(idx_c2up)  = ec_532_c2up(2:n_c2up+1)  .* sc_532;
                    end

                    % 스무딩 (junction + h_top)
                    sm_s = max(1, Ref_c2_dyn - sm_half);
                    sm_e = min(n_dist, Ref_c2_dyn + sm_half);
                    if sm_e-sm_s >= 2
                        ec_1064_combined(sm_s:sm_e) = movmean(ec_1064_combined(sm_s:sm_e), sm_e-sm_s+1, 'omitnan');
                        ec_532_combined(sm_s:sm_e)  = movmean(ec_532_combined(sm_s:sm_e),  sm_e-sm_s+1, 'omitnan');
                    end

                    r_c2top   = (cloud2_h - obs_alt_m) / sind(theta);
                    idx_c2top = max(1, min(fix(r_c2top / res), n_dist));
                    sm_s2 = max(1, idx_c2top - sm_half);
                    sm_e2 = min(n_dist, idx_c2top + sm_half);
                    if sm_e2-sm_s2 >= 2
                        ec_1064_combined(sm_s2:sm_e2) = movmean(ec_1064_combined(sm_s2:sm_e2), sm_e2-sm_s2+1, 'omitnan');
                        ec_532_combined(sm_s2:sm_e2)  = movmean(ec_532_combined(sm_s2:sm_e2),  sm_e2-sm_s2+1, 'omitnan');
                    end

                    for k = (ref_upper_c2+1):n_dist
                        z_k = max(0, min(k*res*sind(theta)+obs_alt_m, 11000));
                        ec_1064_combined(k) = interp1(z_mol_vec, alpha_mol_1064_vec, z_k, 'linear','extrap');
                        ec_532_combined(k)  = interp1(z_mol_vec, alpha_mol_532_vec,  z_k, 'linear','extrap');
                    end
                end
            end
        end

        ExtCoeff_1064(:, ai) = ec_1064_combined;
        ExtCoeff_532(:,  ai) = ec_532_combined;
        RefAlpha_1064(ai)    = ra_1064;
        RefAlpha_532(ai)     = ra_532;

    end  % for ai

    ExtCoeff1064_new{i}    = ExtCoeff_1064;
    ExtCoeff532_new{i}     = ExtCoeff_532;
    ExtCoeffref1064_new{i} = RefAlpha_1064;
    ExtCoeffref532_new{i}  = RefAlpha_532;

    if mod(i,100)==0
        fprintf('  진행: %d / %d (%.1f%%)\n', i, numSets, i/numSets*100);
    end
end
fprintf('✅ 완료: %.1f분\n', toc/60);

%% ========================================================================
%% 후처리: α_mol 제거 → 에어로졸 소산계수
%% ========================================================================
AerosolExt1064 = cell(numSets, 1);
AerosolExt532  = cell(numSets, 1);

for i = 1:numSets
    E1064  = ExtCoeff1064_new{i};
    E532   = ExtCoeff532_new{i};
    n_dist = size(E1064, 1);

    Ea1064 = NaN(size(E1064));
    Ea532  = NaN(size(E532));

    for ai = 1:n_ang
        theta = eleAngle(ai);
        if sind(theta) <= 0; continue; end

        z_beam = (1:n_dist)' * res * sind(theta) + obs_alt_m;
        z_beam = max(0, min(z_beam, 9500));

        am1064 = interp1(z_mol_vec, alpha_mol_1064_vec, z_beam, 'linear','extrap');
        am532  = interp1(z_mol_vec, alpha_mol_532_vec,  z_beam, 'linear','extrap');

        Ea1064(:, ai) = E1064(:, ai) - am1064;
        Ea532(:, ai)  = E532(:, ai)  - am532;
    end

    AerosolExt1064{i} = Ea1064;
    AerosolExt532{i}  = Ea532;
end
fprintf('✅ 에어로졸 소산계수 산출 완료\n');
%% ========================================================================
%% 시각화: PBL / Cloud 비교
%% ========================================================================
close all

testnum_pbl   = 1;        % sample_data has numSets = 1
testnum_cloud = 1;        % no cloud-type case in the sample; re-plots the same PBL scan
cases         = {testnum_pbl, testnum_cloud};

for c = 1:2
    ci         = cases{c};
    timeStr    = datestr(time(ci,1), 'yyyy-mm-dd HH:MM');
    final_type = DetectResult(ci).type;
    h_top_km   = DetectResult(ci).h_top_m / 1000;
    r_ref_km   = DetectResult(ci).r_ref_m / 1000;

    E1064_new = ExtCoeff1064_new{ci};
    E532_new  = ExtCoeff532_new{ci};
    E1064_old = ExtCoeff1064{ci};
    E532_old  = ExtCoeff532{ci};

    %% 격자 생성
    n_new    = size(E1064_new, 1);
    dist_new = (1:n_new) * res / 1000;
    [R_new, TH_new] = meshgrid(dist_new, eleAngle);
    X_new = R_new .* cosd(TH_new);
    Z_new = R_new .* sind(TH_new) + obs_alt_m/1000;

    n_old    = size(E1064_old, 1);
    dist_old = (1:n_old) * res / 1000;
    [R_old, TH_old] = meshgrid(dist_old, eleAngle);
    X_old = R_old .* cosd(TH_old);
    Z_old = R_old .* sind(TH_old) + obs_alt_m/1000;

    xg = linspace(0, 5, 300);
    zg = linspace(0, 3, 200);
    [Xi, Zi] = meshgrid(xg, zg);

    %% scatteredInterpolant 보간
    % E1064_new
    tmp = E1064_new';
    vld = isfinite(X_new(:)) & isfinite(Z_new(:)) & isfinite(tmp(:));
    if sum(vld) >= 4
        F = scatteredInterpolant(X_new(vld), Z_new(vld), tmp(vld), 'linear','none');
        E1064_new_grid = F(Xi, Zi);
    else; E1064_new_grid = NaN(size(Xi)); end

    % E532_new
    tmp = E532_new';
    vld = isfinite(X_new(:)) & isfinite(Z_new(:)) & isfinite(tmp(:));
    if sum(vld) >= 4
        F = scatteredInterpolant(X_new(vld), Z_new(vld), tmp(vld), 'linear','none');
        E532_new_grid = F(Xi, Zi);
    else; E532_new_grid = NaN(size(Xi)); end

    % E1064_old
    tmp = E1064_old';
    vld = isfinite(X_old(:)) & isfinite(Z_old(:)) & isfinite(tmp(:));
    if sum(vld) >= 4
        F = scatteredInterpolant(X_old(vld), Z_old(vld), tmp(vld), 'linear','none');
        E1064_old_grid = F(Xi, Zi);
    else; E1064_old_grid = NaN(size(Xi)); end

    % E532_old
    tmp = E532_old';
    vld = isfinite(X_old(:)) & isfinite(Z_old(:)) & isfinite(tmp(:));
    if sum(vld) >= 4
        F = scatteredInterpolant(X_old(vld), Z_old(vld), tmp(vld), 'linear','none');
        E532_old_grid = F(Xi, Zi);
    else; E532_old_grid = NaN(size(Xi)); end

    % AE (한 번만 계산)
    AE_new = -log(E532_new ./ E1064_new) / log(532/1064);
    AE_old = -log(E532_old ./ E1064_old) / log(532/1064);

    tmp = AE_new';
    vld = isfinite(X_new(:)) & isfinite(Z_new(:)) & isfinite(tmp(:));
    if sum(vld) >= 4
        F = scatteredInterpolant(X_new(vld), Z_new(vld), tmp(vld), 'linear','none');
        AE_new_grid = F(Xi, Zi);
    else; AE_new_grid = NaN(size(Xi)); end

    tmp = AE_old';
    vld = isfinite(X_old(:)) & isfinite(Z_old(:)) & isfinite(tmp(:));
    if sum(vld) >= 4
        F = scatteredInterpolant(X_old(vld), Z_old(vld), tmp(vld), 'linear','none');
        AE_old_grid = F(Xi, Zi);
    else; AE_old_grid = NaN(size(Xi)); end

    % Figure 1: 3행 × 2열 contourf
    figure('Position',[50 50 1400 1000]);
    sgtitle(sprintf('%s | Cell %d | %s | h_{top}=%.2f km', ...
        final_type, ci, timeStr, h_top_km), 'FontSize',13,'FontWeight','bold');

    pd = {
        E1064_old_grid, sprintf('1064nm 기존 (r_{ref}=5km)'),               [0 2];
        E1064_new_grid, sprintf('1064nm 새로운 (r_{ref}=%.2fkm)',r_ref_km),  [0 2];
        E532_old_grid,  sprintf('532nm 기존 (r_{ref}=5km)'),                [0 1];
        E532_new_grid,  sprintf('532nm 새로운 (r_{ref}=%.2fkm)',r_ref_km),   [0 1];
        AE_old_grid,    'AE 기존',                                            [-1 4];
        AE_new_grid,    'AE 새로운',                                          [-1 4];
    };

    for p = 1:6
        ax = subplot(3,2,p);
        zdata = pd{p,1};
        if ~isequal(size(zdata), size(Xi)); zdata = NaN(size(Xi)); end
        contourf(ax, Xi, Zi, zdata, 60, 'LineStyle','none');
        colormap(ax, jet(256)); colorbar(ax);
        caxis(ax, pd{p,3});
        hold(ax,'on');
        yline(ax, h_top_km, 'w-', sprintf('h_{top}=%.2fkm',h_top_km), ...
            'LineWidth',2,'FontSize',8);
        if p <= 4
            xline(ax, r_ref_km, 'w--', sprintf('r_{ref}=%.2fkm',r_ref_km), ...
                'LineWidth',1.5,'FontSize',8);
        end
        hold(ax,'off');
        title(ax, pd{p,2},'FontSize',10);
        xlabel(ax,'Horiz. Dist. (km)');
        ylabel(ax,'Alt. (km a.s.l.)');
        xlim(ax,[0 5]); ylim(ax,[0 2.5]);
        grid(ax,'on'); ax.FontSize = 9;
    end

    % Figure 2: 고각별 프로파일 비교
    ang_plot   = [4 7 10 13];
    ang_labels = compose('%.1f°', eleAngle(ang_plot));
    col_old    = [0.2 0.2 0.8];
    col_new    = [0.8 0.2 0.2];

    figure('Position',[100 50 1400 800]);
    sgtitle(sprintf('프로파일 비교 | %s | Cell %d | %s', ...
        final_type, ci, timeStr), 'FontSize',13,'FontWeight','bold');

    for ai = 1:length(ang_plot)
        ang = ang_plot(ai);

        ax = subplot(length(ang_plot), 2, (ai-1)*2+1);
        hold(ax,'on');
        plot(ax, dist_old, E1064_old(:,ang), '-', 'Color',col_old, ...
            'LineWidth',1.5,'DisplayName','기존 (5km)');
        plot(ax, dist_new, E1064_new(:,ang), '--','Color',col_new, ...
            'LineWidth',1.5,'DisplayName',sprintf('새로운 (%.2fkm)',r_ref_km));
        xline(ax, r_ref_km,'k:','r_{ref}','LineWidth',1.2,'FontSize',8);
        yline(ax, 0,'k-','LineWidth',0.5);
        hold(ax,'off');
        xlabel(ax,'Distance (km)'); ylabel(ax,'\alpha_{1064} (km^{-1})');
        title(ax, sprintf('1064nm | %s',ang_labels{ai}),'FontSize',10);
        legend(ax,'Location','northeast','FontSize',8);
        xlim(ax,[0 6]); ylim(ax,[0 1]); grid(ax,'on');

        ax = subplot(length(ang_plot), 2, (ai-1)*2+2);
        hold(ax,'on');
        plot(ax, dist_old, E532_old(:,ang), '-', 'Color',col_old, ...
            'LineWidth',1.5,'DisplayName','기존 (5km)');
        plot(ax, dist_new, E532_new(:,ang), '--','Color',col_new, ...
            'LineWidth',1.5,'DisplayName',sprintf('새로운 (%.2fkm)',r_ref_km));
        xline(ax, r_ref_km,'k:','r_{ref}','LineWidth',1.2,'FontSize',8);
        yline(ax, 0,'k-','LineWidth',0.5);
        hold(ax,'off');
        xlabel(ax,'Distance (km)'); ylabel(ax,'\alpha_{532} (km^{-1})');
        title(ax, sprintf('532nm | %s',ang_labels{ai}),'FontSize',10);
        legend(ax,'Location','northeast','FontSize',8);
        xlim(ax,[0 6]); ylim(ax,[0 2]); grid(ax,'on');
    end

end  % for c = 1:2

%% ========================================================================
%% ASOS 자료 비교
%% ========================================================================
opts = detectImportOptions('ASOS_sample.csv');
opts.Encoding = 'UTF-8';   % sample file is UTF-8, not EUC-KR
ASOS = readtable('ASOS_sample.csv', opts);
t_asos  = datetime(ASOS{:,3},  'InputFormat','yyyy-MM-dd HH:mm');
T_asos  = ASOS{:,4};
P_asos  = ASOS{:,16};
RH_asos = ASOS{:,12};
CL_asos = ASOS{:,27};   % 중하층 운량
CB_asos = ASOS{:,29};   % 최저운고 (100 m)
Vis_asos= ASOS{:,30};
WS_asos = ASOS{:,8};    % 풍속 (m/s)
WD_asos = ASOS{:,10};   % 풍향 (°, 북=0/360, 남=180)
% 풍향 기준 분류
% 해풍: 남~남서풍 (135°~270°)
% 육풍: 북~북동풍 (315°~360° or 0°~45°)

is_seabreeze = (WD_asos >= 135 & WD_asos <= 270) & WS_asos >= 1.0;
is_landbreeze = ((WD_asos >= 315 | WD_asos <= 45)) & WS_asos >= 1.0;

t_lidar    = time(:,1);
idx_cloud  = find(strcmp({DetectResult.type}, 'Cloud'));
t_cloud    = t_lidar(idx_cloud);
h_cloud_km = [DetectResult(idx_cloud).h_top_m]' / 1000;
idx_pbl    = find(strcmp({DetectResult.type}, 'PBL'));
t_pbl      = t_lidar(idx_pbl);
h_pbl_km   = [DetectResult(idx_pbl).h_top_m]' / 1000;


%% Cloud height 비교

%% ========================================================================
%% Hourly synchronized scatter comparison
%% Lidar vs ERA5 / ASOS
%% ========================================================================

% ------------------------------------------------------------------------
% 1. Unit conversion and invalid value handling
% ------------------------------------------------------------------------

% ASOS cloud base height: 100 m unit -> km
CB_asos_km = double(CB_asos) * 0.1;

% Invalid ASOS cloud base values
CB_asos_km(CB_asos_km <= 0 | CB_asos_km > 10) = NaN;

% ERA5 unit check
% If era5_blh and era5_cbh are in meters, uncomment below.
% era5_blh = era5_blh / 1000;
% era5_cbh = era5_cbh / 1000;

% Invalid ERA5 values
era5_blh(era5_blh <= 0 | era5_blh > 10) = NaN;
era5_cbh(era5_cbh <= 0 | era5_cbh > 10) = NaN;

% ------------------------------------------------------------------------
% 2. Hourly aggregation
% ------------------------------------------------------------------------
% Median is used to reduce the influence of outliers.

TT_lidar_cloud = hourlyAggTT(t_cloud, h_cloud_km, 'LidarCloud');
TT_lidar_pbl   = hourlyAggTT(t_pbl,   h_pbl_km,   'LidarPBL');

TT_asos_cloud  = hourlyAggTT(t_asos,  CB_asos_km, 'ASOSCloud');

TT_era5_cbh    = hourlyAggTT(era5_time, era5_cbh, 'ERA5Cloud');
TT_era5_blh    = hourlyAggTT(era5_time, era5_blh, 'ERA5PBL');

% ------------------------------------------------------------------------
% 3. Synchronization by hourly timestamp
% ------------------------------------------------------------------------

TT_pbl_cmp = synchronize(TT_lidar_pbl, TT_era5_blh, 'intersection');
TT_cloud_asos_cmp = synchronize(TT_lidar_cloud, TT_asos_cloud, 'intersection');
TT_cloud_era_cmp  = synchronize(TT_lidar_cloud, TT_era5_cbh, 'intersection');

% Remove missing rows
TT_pbl_cmp        = rmmissing(TT_pbl_cmp);
TT_cloud_asos_cmp = rmmissing(TT_cloud_asos_cmp);
TT_cloud_era_cmp  = rmmissing(TT_cloud_era_cmp);

% ------------------------------------------------------------------------
% 4. Scatter plots with 1:1 line and regression line
% ------------------------------------------------------------------------

figure('Position',[100 100 1500 480]);

subplot(1,3,1);
Stats_PBL_ERA5 = scatterWithRegression( ...
    TT_pbl_cmp.LidarPBL, TT_pbl_cmp.ERA5PBL, ...
    'Lidar h_{PBL} (km)', ...
    'ERA5 BLH (km)', ...
    'PBL height: Lidar vs ERA5');

subplot(1,3,2);
Stats_Cloud_ASOS = scatterWithRegression( ...
    TT_cloud_asos_cmp.LidarCloud, TT_cloud_asos_cmp.ASOSCloud, ...
    'Lidar h_{cloud} (km)', ...
    'ASOS cloud base (km)', ...
    'Cloud height: Lidar vs ASOS');

subplot(1,3,3);
Stats_Cloud_ERA5 = scatterWithRegression( ...
    TT_cloud_era_cmp.LidarCloud, TT_cloud_era_cmp.ERA5Cloud, ...
    'Lidar h_{cloud} (km)', ...
    'ERA5 CBH (km)', ...
    'Cloud height: Lidar vs ERA5');

sgtitle('Hourly synchronized comparison of PBL and cloud height', ...
    'FontSize',13,'FontWeight','bold');

% ------------------------------------------------------------------------
% 5. Summary statistics table
% ------------------------------------------------------------------------

Comparison = [
    "PBL: Lidar vs ERA5";
    "Cloud: Lidar vs ASOS";
    "Cloud: Lidar vs ERA5"
];

StatsTable = table( ...
    Comparison, ...
    [Stats_PBL_ERA5.N;    Stats_Cloud_ASOS.N;    Stats_Cloud_ERA5.N], ...
    [Stats_PBL_ERA5.R;    Stats_Cloud_ASOS.R;    Stats_Cloud_ERA5.R], ...
    [Stats_PBL_ERA5.R2;   Stats_Cloud_ASOS.R2;   Stats_Cloud_ERA5.R2], ...
    [Stats_PBL_ERA5.RMSE; Stats_Cloud_ASOS.RMSE; Stats_Cloud_ERA5.RMSE], ...
    [Stats_PBL_ERA5.MAE;  Stats_Cloud_ASOS.MAE;  Stats_Cloud_ERA5.MAE], ...
    [Stats_PBL_ERA5.Bias; Stats_Cloud_ASOS.Bias; Stats_Cloud_ERA5.Bias], ...
    [Stats_PBL_ERA5.Slope; Stats_Cloud_ASOS.Slope; Stats_Cloud_ERA5.Slope], ...
    [Stats_PBL_ERA5.Intercept; Stats_Cloud_ASOS.Intercept; Stats_Cloud_ERA5.Intercept], ...
    'VariableNames', {'Comparison','N','R','R2','RMSE_km','MAE_km','Bias_km','Slope','Intercept_km'} ...
);

disp(StatsTable);

function TT = hourlyAggTT(t, x, varName)
    % Convert to column vectors
    t = t(:);
    x = x(:);

    % Valid data only
    valid = ~isnat(t) & ~isnan(x);
    t = t(valid);
    x = x(valid);

    % Sort by time
    [t, idx] = sort(t);
    x = x(idx);

    % Hourly bin
    t_hour = dateshift(t, 'start', 'hour');

    % Median aggregation
    [G, t_unique] = findgroups(t_hour);
    x_hour = splitapply(@(v) median(v, 'omitnan'), x, G);

    % Timetable
    TT = timetable(t_unique, x_hour, 'VariableNames', {varName});
end

function Stats = scatterWithRegression(x, y, xlab, ylab, ttl)

    % Column vectors
    x = x(:);
    y = y(:);

    % Remove NaN
    valid = ~isnan(x) & ~isnan(y);
    x = x(valid);
    y = y(valid);

    % Basic check
    if numel(x) < 2
        scatter(x, y, 35, 'filled');
        xlabel(xlab); ylabel(ylab); title(ttl);
        grid on; box on;
        Stats = struct('N',numel(x),'R',NaN,'R2',NaN,'RMSE',NaN, ...
                       'MAE',NaN,'Bias',NaN,'Slope',NaN,'Intercept',NaN);
        return;
    end

    % Scatter
    scatter(x, y, 35, 'filled', 'MarkerFaceAlpha', 0.65);
    hold on;

    % Axis limits
    limMin = min([x; y]);
    limMax = max([x; y]);

    margin = 0.05 * (limMax - limMin);
    if margin == 0
        margin = 0.1;
    end

    limMin = max(0, limMin - margin);
    limMax = limMax + margin;

    % 1:1 line
    plot([limMin limMax], [limMin limMax], 'k--', ...
        'LineWidth', 1.2, 'DisplayName', '1:1 line');

    % Linear regression: y = a*x + b
    p = polyfit(x, y, 1);
    slope = p(1);
    intercept = p(2);

    xfit = linspace(limMin, limMax, 100);
    yfit = polyval(p, xfit);

    plot(xfit, yfit, 'r-', 'LineWidth', 1.5, ...
        'DisplayName', 'Linear fit');

    % Statistics
    diff = y - x;

    N = numel(x);
    R = corr(x, y, 'Rows', 'complete');
    R2 = R^2;
    RMSE = sqrt(mean(diff.^2, 'omitnan'));
    MAE = mean(abs(diff), 'omitnan');
    Bias = mean(diff, 'omitnan');

    % Plot formatting
    xlabel(xlab, 'FontSize', 10);
    ylabel(ylab, 'FontSize', 10);
    title(ttl, 'FontSize', 11);
    grid on; box on; axis square;
    xlim([limMin limMax]);
    ylim([limMin limMax]);

    legend('Location','southeast','FontSize',8);

    % Text annotation
    txt = sprintf(['N = %d\n' ...
                   'R = %.2f\n' ...
                   'R^2 = %.2f\n' ...
                   'RMSE = %.2f km\n' ...
                   'MAE = %.2f km\n' ...
                   'Bias = %.2f km\n' ...
                   'y = %.2fx %+ .2f'], ...
                   N, R, R2, RMSE, MAE, Bias, slope, intercept);

    text(0.05, 0.95, txt, ...
        'Units','normalized', ...
        'VerticalAlignment','top', ...
        'BackgroundColor','w', ...
        'EdgeColor',[0.6 0.6 0.6], ...
        'FontSize',8);

    hold off;

    % Output structure
    Stats = struct();
    Stats.N = N;
    Stats.R = R;
    Stats.R2 = R2;
    Stats.RMSE = RMSE;
    Stats.MAE = MAE;
    Stats.Bias = Bias;
    Stats.Slope = slope;
    Stats.Intercept = intercept;
end
