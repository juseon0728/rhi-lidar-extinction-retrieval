function [Distance_Ext, ExtCoeff, RefAlpha] = ECelevations(r_width, res, angles, Ref_Index, AE_K, Movmean, RCS)

REFERENCE_index = Ref_Index;

% 참조점 소산계수
for j = 1:angles
    ALPHA_REFERENCE1(1,j) = find_reference_alpha(Movmean(:,j), REFERENCE_index, r_width, res);
end
RefAlpha = ALPHA_REFERENCE1;

% 거리 벡터
for k = 1:Ref_Index
    Distance_Ext(k) = k * res;
end

% UP1 계산
for j = 1:angles
    UP1(:,j) = exp((RCS(1:REFERENCE_index,j) - RCS(REFERENCE_index,j)) / AE_K);
end
UP_N1 = UP1;

% ★ 핵심 수정: k별로 k~Ref_Index 누적합 계산
for j = 1:angles
    for k = 1:REFERENCE_index
        UP_SUM1(k,j) = sum(UP1(k:REFERENCE_index,j), 'omitnan') * res;
    end
end

% Klett 역산
for j = 1:angles
    New_DOWN1(:,j) = 1./RefAlpha(1,j) + 2/AE_K * UP_SUM1(:,j);
    ExtCoeff(:,j)  = real(UP_N1(:,j) ./ New_DOWN1(:,j))*1000;
end

end
