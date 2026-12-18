function clean_adcptools_examples()
hdir = fullfile(helpers.adcptools_root, 'docs', 'example_html');
%rmdir(fullfile(hdir, 'helpsearch-v4_en'))
delete(fullfile(hdir,'*.html'))
end