function clean_adcptools_tutorial()
    hdir = fullfile(helpers.adcptools_root, 'tutorial', 'html');
    %rmdir(fullfile(hdir, 'helpsearch-v4_en'))
    delete(fullfile(hdir,'*.html'))
end