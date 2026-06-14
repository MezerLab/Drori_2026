function htxt = regressfig_inset_summary(ax, mdl)

        
    r_sqr = mdl.Rsquared.Ordinary;
    anv = anova(mdl,'summary');
    pval = anv{'Model','pValue'};

    p_str = pval_str(pval);
    p_str = strrep(p_str,'p','\itp\rm');

    if length(mdl.Formula.PredictorNames) > 1
        r_str = sprintf('\\itR^2\\rm = %.2f',r_sqr);
    else
        r_str = sprintf('\\itR^2\\rm = %.2f\n\\itr\\rm = %.2f',r_sqr,sign(mdl.Coefficients.Estimate(2))*sqrt(r_sqr));
    end
    txt = sprintf('%s\n%s',r_str,p_str);

    htxt = text(ax,0,0,txt,...
        FontName='Courier 10 Pitch',...
        FontSize=12,...
        Color = [1 1 1]* 0.3,...
        HorizontalAlignment='left',VerticalAlignment='cap');

    htxt.Units = 'normalized';
    htxt.Position = [.05 .97 0];

    if pval < .05
        htxt.Color = [120, 0, 0]/255;
    end


    % Multiple Regression: add p-vals of each variable
    if length(mdl.Formula.PredictorNames) > 1
        anv = anova(mdl);
        p_tbl = anv(anv.Properties.RowNames(ismember(anv.Properties.RowNames,mdl.Formula.PredictorNames)),"pValue");
        if ~isempty(p_tbl)
            varnames = string(strrep(p_tbl.Properties.RowNames,"_"," "));
            txt_p = arrayfun(@(a,b) sprintf("\\itp_{%s}\\rm = %.1g",a,b), varnames, p_tbl.pValue);
            htxt.String = [htxt.String; txt_p];
        end
    end
