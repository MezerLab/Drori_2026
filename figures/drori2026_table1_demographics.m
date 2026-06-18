function drori2026_table1_demographics(Export, force_reanalysis)

force_reanalysis = exist("force_reanalysis","var") && force_reanalysis;
Export = exist("Export","var") && Export;

% Load analysis
Demo = drori2026_demographics(force_reanalysis);
table1 = Demo.results.table;
footnote = Demo.results.table_footnote;
footnote2 = Demo.results.table_footnote2;

cfg = drori2026_config();

% Display Table and Footnotes
fprintf("DRORI 2026 TABLE 1\n");
disp(table1);
fprintf("%s\n%s\n",footnote,footnote2);


% save table (Drori 2026 Table 1)
if Export
    outdir = fullfile(cfg.outdir, "display_items/Tables");
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end
    tbl_filename = fullfile(outdir,"Table1_demographics.xlsx");
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(table1,tbl_filename,WriteVariableNames=true);
    fprintf("Table 1 saved in: %s\n", tbl_filename);
    
    txtfile_name = fullfile(outdir,"Table1_demographics_footnotes.txt");
    fid = fopen(txtfile_name, "w");

    fprintf(fid, "%s\n%s\n",footnote,footnote2);
    fclose(fid);
    fprintf("Table 1 footnotes saved in: %s\n", txtfile_name);

end
