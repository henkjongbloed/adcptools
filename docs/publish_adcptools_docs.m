function publish_adcptools_docs(varargin)


force_publish = false;
for carg = 1:nargin
    curarg = varargin{carg};
    if isstring(curarg)
        if strcmp(curarg,"force_publish")
            force_publish = true;
            fprintf("Forcing publication of documentation, overwriting existing documentation... \n")
        else
            assert(all(istutmember(curarg, names),"all"),...
                "All given names should match a filename")
            names = curarg;
        end
    else
        error("Can only handle string input")
    end
end


mfiles = fullfile(helpers.adcptools_root, 'src');

hfiles = fullfile(helpers.adcptools_root, 'docs', 'documentation_html');

if force_publish
    m2html('mfiles', 'src', 'htmldir', hfiles, 'recursive','on');
end

end