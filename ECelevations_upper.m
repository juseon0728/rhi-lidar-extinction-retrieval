function [Distance_Ext, ExtCoeff, RefAlpha] = ECelevations_upper(res, angles, idx_start, idx_end, AE_K, RCS, alpha_mol_ref)
% 상위 고도 Klett 역산 (분자 소산계수 참조)
% idx_start : Ref_Index_dyn (PBL/Cloud top 기준 참조점)
% idx_end   : ref_fixed     (10 km 분자 참조점)
% alpha_mol_ref : idx_end 고도에서의 분자 소산계수 [km^-1]

if isscalar(alpha_mol_ref)
    RefAlpha = repmat(alpha_mol_ref, 1, angles);
else
    RefAlpha = alpha_mol_ref;
end

n_upper = idx_end - idx_start + 1;

% 거리 벡터
for k = 1:n_upper
    Distance_Ext(k) = (idx_start + k - 1) * res;
end

% 상위 구간 RCS 추출
RCS_upper = RCS(idx_start:idx_end, :);   % n_upper x angles

% UP1: 참조점(idx_end → 로컬 n_upper) 기준 정규화
for j = 1:angles
    UP1(:,j) = exp((RCS_upper(:,j) - RCS_upper(n_upper,j)) / AE_K);
end
UP_N1 = UP1;

% UP_SUM: 각 거리 k마다 k~n_upper 누적합 (핵심 수정)
for j = 1:angles
    for k = 1:n_upper
        UP_SUM1(k,j) = sum(UP1(k:n_upper,j), 'omitnan') * res;
    end
end

% Klett 역산
for j = 1:angles
    New_DOWN1(:,j) = 1./RefAlpha(1,j) + 2/AE_K * UP_SUM1(:,j);
    ExtCoeff(:,j)  = real(UP_N1(:,j) ./ New_DOWN1(:,j))*1000;
end

end
