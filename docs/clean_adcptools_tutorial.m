function clean_adcptools_tutorial()
    hdir = fullfile(helpers.adcptools_root, 'docs', 'tutorial_html');
    %rmdir(fullfile(hdir, 'helpsearch-v4_en'))
    delete(fullfile(hdir,'*.html'))
end