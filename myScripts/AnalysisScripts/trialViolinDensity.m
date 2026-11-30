function [positions,density,bandwidth] = trialViolinDensity(values)
    %TRIALVIOLINDENSITY Gaussian KDE with R bw.nrd0 and geom_violin trim=TRUE.
    % Direct Gaussian evaluation; R density() uses a binned FFT approximation,
    % so small numerical differences in the outline are expected.
    values = sort(values(isfinite(values)));
    values = values(:);
    n = numel(values);
    positions = []; density = []; bandwidth = NaN;
    if n < 2
        return
    end
    % R quantile default (type 7), rather than MATLAB's default quartile rule.
    quartiles = interp1((0:n-1)'/(n-1),values,[0.25,0.75]);
    spread = min(std(values),diff(quartiles)/1.34);
    if spread == 0
        spread = std(values);
    end
    if spread == 0
        spread = abs(values(1));
    end
    if spread == 0
        spread = 1;
    end
    bandwidth = 0.9*spread*n^(-1/5);
    positions = linspace(min(values),max(values),512)';
    z = (positions-values')/bandwidth;
    density = mean(exp(-0.5*z.^2),2)/(bandwidth*sqrt(2*pi));
end
