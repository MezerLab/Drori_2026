function p = nested_pvalue(mdl_reduced, mdl_full)

SSE_r = mdl_reduced.SSE;
SSE_f = mdl_full.SSE;

df_r = mdl_reduced.DFE;
df_f = mdl_full.DFE;

df_num = df_r - df_f;
df_den = df_f;

F = ((SSE_r - SSE_f)/df_num) / (SSE_f/df_den);

p = 1 - fcdf(F, df_num, df_den);

end