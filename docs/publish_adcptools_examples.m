function publish_adcptools_examples(varargin)
% publishes all adcptools examples.
%
%   publish_adcptools_examples() publishes all ADCPtools tutorial in the html
%   folder. Only publishes files that were modified after html creation.
%   Files that have a corresponding html that is newer, are run, but not
%   published
%
%   publish_adcptools_examples(["name1 name2"]) Do the above, but only for the given
%   files
%
%   publish_adcptools_examples(..., "force_publish",...) force publication of all
%   files, regardless of what was generated before.


%% ADCPTools examples
%
% * <example1_riverbend.html Example 1: Flow in a river bend> 
% * <example2_tidal.html Example 2: Tidal flow in an estuary> 
% * <example3_sediment.html Example 3: ADCP-backscatter sediment calibration> 
% * <example4_salt.html Example 4: Salt transport> 

    close all
    force_publish = false; %toggle for debugging.
    names = [ ...
        "main",...
        "example1_riverbend",...
        "example2_tidal",...
        "example3_sediment",...
        "example4_salt"];

    for carg = 1:nargin
        curarg = varargin{carg};
        if isstring(curarg)
            if strcmp(curarg,"force_publish")
                force_publish = true;
            else
                assert(all(istutmember(curarg, names),"all"),...
                    "All given names should match a filename")
                names = curarg;
            end
        else
            error("Can only handle string input")
        end
    end


    % note that the order of publishing the files matters, since the code
    % in the help files builds on code from previous files
    is_modified = publish_or_run(force_publish, names);
    close all
    
    %if is_modified
        % hdir = fullfile(helpers.adcptools_root, 'tutorial', 'html');
        % Refresh MATLAB's custom-toolbox registry after changing info.xml
        % or moving the Help location, before building the search index.
        % rehash toolboxcache
        % builddocsearchdb(hdir)
    %end

    fprintf("Built ADCPTools examples. Run open_adcptools_examples() to view the generated html files... \n")

end

function mod = publish_or_run(fpublish, name)
    mdir = fullfile(helpers.adcptools_root, 'docs', 'example_scripts');
    hdir = fullfile(helpers.adcptools_root, 'docs', 'example_html');
    mod = false;
    n_files = numel(name);
    for cf = 1:n_files
        generate_tutorial = false;
        % check if html exist
        html_name = fullfile(hdir, name(cf) + ".html");
        m_name = fullfile(mdir, name(cf) + ".m");
        assert(exist(m_name,'file'), ...
            m_name + " does not exist")
        if exist(html_name,'file')
            d = dir(html_name);
            html_time = d.datenum;
            d = dir(m_name);
            m_time = d.datenum;
            if html_time < m_time
                generate_tutorial = true;
            end
        else
            generate_tutorial = true;
        end
        if fpublish || generate_tutorial
            fprintf("Publishing %s... \n", m_name)
            publish(m_name, outputDir = hdir);
            mod = true;
        else
            evalin('base', "run('" + m_name + "')")
        end
    end
end

function recursive_publish(path, outpath)
    files = dir(fullfile(path, '*.m'));
    for cf = 1:numel(files)
        publish(files(cf).name, outputDir=outpath,...
            evalCode=false,showCode=false);
    end
    subpkg = dir(fullfile(path, '+*'));
    subpkg(~[subpkg.isdir])=[];
    for cs = 1:numel(subpkg)
        html_dir = fullfile(outpath, subpkg(cs).name(2:end));
        if ~exist(html_dir,"dir")
            mkdir(html_dir)
        end
        recursive_publish(subpkg(cs).name, html_dir)
    end
end

