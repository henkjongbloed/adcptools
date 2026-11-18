function clean_adcptools_tutorial()
    rmdir(fullfile('../html', 'helpsearch*'))
    delete(fullfile('../html','*.html'))
end