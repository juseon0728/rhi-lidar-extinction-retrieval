function asos_data = load_asos_data(asos_file, time_range)
%% ASOS 기상청 관측자료 로드 및 전처리
% Input:
%   asos_file  : ASOS CSV 파일 경로 (EUC-KR 인코딩)
%   time_range : [시작시간, 종료시간] datetime 배열 (선택, 생략 시 전체 사용)
%               예) [datetime('2025-07-16 08:00'), datetime('2025-07-16 18:00')]
% Output:
%   asos_data  : 구조체
%     .datetime           : datetime 배열
%     .temp_C             : 기온 시계열 [°C]
%     .pressure_hPa       : 현지기압 시계열 [hPa]
%     .temp_C_mean        : 기온 평균 [°C]
%     .pressure_hPa_mean  : 현지기압 평균 [hPa]
%     .temp_C_std         : 기온 표준편차
%     .pressure_hPa_std   : 기압 표준편차
%     .n_valid            : 유효 데이터 수

    fprintf('========== ASOS 데이터 로드 ==========\n');

    %% 1. CSV 읽기 (EUC-KR → MATLAB은 자동처리)
    if ~exist(asos_file, 'file')
        error('ASOS 파일을 찾을 수 없습니다: %s', asos_file);
    end

    % readtable: 헤더 1행, 한글 컬럼명 → 자동 변환됨
    opts = detectImportOptions(asos_file, 'Encoding', 'EUC-KR');
    opts.VariableNamingRule = 'preserve';
    raw = readtable(asos_file, opts);

    fprintf('전체 데이터: %d개 레코드\n', height(raw));

    %% 2. 필요 컬럼 추출 (위치 기반 - 컬럼명 인코딩 우회)
    % Col 3: 일시, Col 4: 기온, Col 5: 기온QC, Col 16: 현지기압, Col 17: 기압QC
    datetime_str  = raw{:, 3};   % 일시
    temp_raw      = raw{:, 4};   % 기온(°C)
    temp_qc       = raw{:, 5};   % 기온 QC플래그
    press_raw     = raw{:, 16};  % 현지기압(hPa)
    press_qc      = raw{:, 17};  % 현지기압 QC플래그

    %% 3. datetime 파싱
    if iscell(datetime_str)
        dt = datetime(datetime_str, 'InputFormat', 'yyyy-MM-dd H:mm', ...
                      'Locale', 'ko_KR');
    else
        dt = datetime_str;
    end

    %% 4. 수치 변환 (cell → double 대응)
    temp_raw  = convert_to_double(temp_raw);
    temp_qc   = convert_to_double(temp_qc);
    press_raw = convert_to_double(press_raw);
    press_qc  = convert_to_double(press_qc);

    %% 5. QC 필터링
    % QC플래그: 정상=0(또는 NaN), 의심=1~9 → 0만 사용
    % 기온 QC: 0 또는 NaN이면 정상
    valid_temp  = isnan(temp_qc)  | (temp_qc  == 0);
    valid_press = isnan(press_qc) | (press_qc == 0);
    valid_val   = ~isnan(temp_raw) & ~isnan(press_raw);
    valid_mask  = valid_temp & valid_press & valid_val;

    fprintf('QC 통과: %d / %d개 (기온 불량: %d, 기압 불량: %d)\n', ...
        sum(valid_mask), length(valid_mask), ...
        sum(~valid_temp), sum(~valid_press));

    %% 6. 시간 범위 필터링 (선택적)
    if nargin >= 2 && ~isempty(time_range)
        t_start = time_range(1);
        t_end   = time_range(2);
        time_mask = (dt >= t_start) & (dt <= t_end);
        valid_mask = valid_mask & time_mask;
        fprintf('시간 범위 필터: %s ~ %s → %d개\n', ...
            datestr(t_start), datestr(t_end), sum(valid_mask));
    end

    if sum(valid_mask) == 0
        error('유효한 ASOS 데이터가 없습니다. 시간 범위 또는 QC 조건을 확인하세요.');
    end

    %% 7. 필터링된 데이터
    asos_data.datetime          = dt(valid_mask);
    asos_data.temp_C            = temp_raw(valid_mask);
    asos_data.pressure_hPa      = press_raw(valid_mask);

    %% 8. 통계 (기존 aws_data 호환 필드)
    asos_data.temp_C_mean       = mean(asos_data.temp_C,       'omitnan');
    asos_data.temp_C_std        = std(asos_data.temp_C,        'omitnan');
    asos_data.pressure_hPa_mean = mean(asos_data.pressure_hPa, 'omitnan');
    asos_data.pressure_hPa_std  = std(asos_data.pressure_hPa,  'omitnan');
    asos_data.n_valid           = sum(valid_mask);

    %% 9. 출력
    fprintf('\n--- ASOS 관측 요약 ---\n');
    fprintf('유효 데이터 수 : %d개\n',   asos_data.n_valid);
    fprintf('관측 시작      : %s\n',      datestr(asos_data.datetime(1)));
    fprintf('관측 종료      : %s\n',      datestr(asos_data.datetime(end)));
    fprintf('기온     : %.2f ± %.2f °C\n',  asos_data.temp_C_mean, asos_data.temp_C_std);
    fprintf('현지기압 : %.2f ± %.2f hPa\n', asos_data.pressure_hPa_mean, asos_data.pressure_hPa_std);
    fprintf('=====================================\n\n');
end

%% 내부 헬퍼: cell/char/double → double 변환
function out = convert_to_double(x)
    if isnumeric(x)
        out = double(x);
    elseif iscell(x)
        out = cellfun(@(v) parse_val(v), x);
    else
        out = nan(size(x));
    end
end

function v = parse_val(s)
    if isempty(s) || (ischar(s) && all(isspace(s)))
        v = NaN;
    elseif isnumeric(s)
        v = double(s);
    else
        v = str2double(strtrim(s));
    end
end