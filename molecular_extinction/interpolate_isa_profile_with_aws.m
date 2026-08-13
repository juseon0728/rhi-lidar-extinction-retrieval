function [temperature, pressure] = interpolate_isa_profile_with_aws(unique_heights, isa_data, aws_data, station_height)
%% ISA 프로파일을 AWS 실측값으로 보정
% Input:
%   unique_heights: 고도 배열 (m)
%   isa_data: ISA 표준대기 데이터
%   aws_data: AWS 관측 데이터 (load_aws_data 출력)
%   station_height: AWS 관측소 고도 (m a.s.l.)
% Output:
%   temperature: 보정된 온도 프로파일 (K)
%   pressure: 보정된 기압 프로파일 (Pa)

    fprintf('========== ISA 프로파일 AWS 보정 ==========\n');
    
    % AWS 관측값 (SI 단위로 변환)
    T_aws = aws_data.temp_C_mean + 273.15;  % K
    P_aws = aws_data.pressure_hPa_mean * 100; % Pa
    
    % ISA 모델에서 관측소 고도의 표준값 계산
    T_isa_station = interp1(isa_data.height, isa_data.temperature, station_height, 'linear', 'extrap');
    P_isa_station = interp1(isa_data.height, isa_data.pressure, station_height, 'linear', 'extrap');
    
    fprintf('관측소 고도: %.1f m a.s.l.\n', station_height);
    fprintf('ISA 표준값 - 기온: %.2f K, 기압: %.2f hPa\n', T_isa_station, P_isa_station/100);
    fprintf('AWS 실측값 - 기온: %.2f K, 기압: %.2f hPa\n', T_aws, P_aws/100);
    fprintf('차이 - 기온: %+.2f K, 기압: %+.2f hPa\n', ...
        T_aws - T_isa_station, (P_aws - P_isa_station)/100);
    
    % 보정 방법 1: Offset 보정 (간단한 방법)
    % ISA 프로파일에 관측소에서의 차이를 더해줌
    T_offset = T_aws - T_isa_station;
    P_ratio = P_aws / P_isa_station;
    
    % 고도별 ISA 값 계산
    T_isa = interp1(isa_data.height, isa_data.temperature, unique_heights, 'linear', 'extrap');
    P_isa = interp1(isa_data.height, isa_data.pressure, unique_heights, 'linear', 'extrap');
    
    % 보정 적용
    temperature = T_isa + T_offset;  % 온도는 offset 보정
    pressure = P_isa * P_ratio;      % 기압은 비율 보정
    
    fprintf('\n보정 방법: 온도 offset (%.2f K), 기압 ratio (%.4f)\n', T_offset, P_ratio);
    
    % 보정 결과 통계
    fprintf('\n--- 보정 결과 ---\n');
    fprintf('고도 범위: %.0f ~ %.0f m\n', min(unique_heights), max(unique_heights));
    fprintf('온도 범위: %.2f ~ %.2f K\n', min(temperature), max(temperature));
    fprintf('기압 범위: %.2f ~ %.2f hPa\n', min(pressure)/100, max(pressure)/100);
    fprintf('======================================\n\n');
end