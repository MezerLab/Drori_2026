function [str, str_formatted] = pval_str(p)

Alpha = 0.05;

if p == 0
    str = 'p = 0';
elseif p < 0.0001
    str = sprintf('p < 10^{-%.0f}', ceil(-log10(p)) - 1);
elseif p < Alpha
    str = sprintf('p = %.1g',p);
else
    str = sprintf('p = %.2f',p);
end


str_formatted = strrep(str,'p','\itp\rm');