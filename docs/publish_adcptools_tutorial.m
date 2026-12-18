function publish_adcptools_tutorial(varargin)
% publishes all adcptools tutorials.
%
%   publish_adcptools_tutorial() publishes all ADCPtools tutorial in the html
%   folder. Only publishes files that were modified after html creation.
%   Files that have a corresponding html that is newer, are run, but not
%   published
%
%   publish_adcptools_tutorial(["name1 name2"]) Do the above, but only for the given
%   files
%
%   publish_adcptools_tutorial(..., "force_publish",...) force publication of all
%   files, regardless of what was generated before.


%% ADCPTools workflow
% *Preprocessing*
% * <pre_processing.html Reading in the data> 
% * <reading_data.html Reading in the data> 
% * <initial_inspection.html Initial inspection and quality control>
% * <vertical_positioning.html Vertical Positioning of the VM-ADCP>
% * <horizontal_positioning.html Horizontal Positioning of the VM-ADCP>
% *Processing*
% * <repeat_transect_processing.html Repeat transect processing>
% * <data_selection.html Data selection and filtering>
% * <bathymetry_loess.html Bathymetry generation>
% * <cross_section.html Empirical model>
% * <mesh_construction.html Mesh construction>
% * <timebased_solving.html Time-based solving: River bend>
% * <empirical_model.html Location-based solving: Empirical model>
% * <regularized_locationbased_solving.html Location-based solving: Regularization>
% *Postprocessing*
% * <post_processing.html Post-processing>
% * <goodness_of_fit.html Investigating goodness-of-fit>
% * <evaluate_solution.html Evaluate and interpolate solution on a regular grid>
% * <plot_solution.html Plotting the solution>
% * <decompose_solution.html Cross-sectionally decompose the solution>
% * <further_reading.html Further reading and other applications>

    close all
    force_publish = false; %toggle for debugging.
    names = [ ...
        "main",...
        "pre_processing",...
        "reading_data",...
        "initial_inspection",...
        "vertical_positioning",...
        "horizontal_positioning",...
        "repeat_transect_processing",...
        "data_selection",...
        "bathymetry_loess",...
        "cross_section",...
        "mesh_construction",...
        "timebased_solving",...
        "empirical_model",...
        "regularized_locationbased_solving",...
        "post_processing",...
        "goodness_of_fit",...
        "evaluate_solution",...
        "plot_solution",...
        "decompose_solution",...
        "further_reading"...
    ];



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

    fprintf("Built ADCPTools tutorial. Run open_adcptools_tutorial() to view the generated html files... \n")

end

function mod = publish_or_run(fpublish, name)
    mdir = fullfile(helpers.adcptools_root, 'docs', 'tutorial_scripts');
    hdir = fullfile(helpers.adcptools_root, 'docs', 'tutorial_html');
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

