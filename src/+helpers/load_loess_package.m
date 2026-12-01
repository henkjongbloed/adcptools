function tf = load_loess_package()
%LOAD_LOESS_PACKAGE Check whether the bundled LOESS MEX is usable.
%   TF = helpers.load_loess_package() returns true when the platform-
%   specific bundled MEX file is present.
%
%   The LOESS implementation lives in the local +loess namespace and is
%   therefore available through the package-qualified name loess.loess.
%   This function deliberately does not compile source code automatically:
%   compiling requires externally installed CGAL, Eigen, and Boost libraries
%   and must never depend on a caller's working directory or local paths.
%
%   A MEX binary can terminate MATLAB when it is binary-incompatible. For
%   that reason this function does not execute the MEX as a probe.
%
%   See also LOESS.LOESS, LOESS.COMPILE_LOESS

    loessFolder = fullfile(helpers.adcptools_root, 'src', ...
        'processing', '+loess');
    mexFile = fullfile(loessFolder, ['loess.', mexext]);

    tf = isfile(mexFile);
    if ~tf
        warning('ADCPtools:Loess:MexUnavailable', ...
            ['The bundled LOESS MEX is unavailable for this platform ', ...
             '(%s). Expected: %s. Install a compatible prebuilt MEX or ', ...
             'compile it manually with loess.compile_loess.'], ...
            mexext, mexFile)
    end
end
