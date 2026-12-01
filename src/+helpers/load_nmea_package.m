function tf = load_nmea_package()
%LOAD_NMEA_PACKAGE Check whether the bundled NMEA namespace is available.
%   The NMEA reader is a local +nmea namespace below src/io. Starting
%   ADCPtools adds src recursively, so no path manipulation is necessary.

    nmeaClass = fullfile(helpers.adcptools_root, 'src', 'io', ...
        '+nmea', 'Message.m');
    tf = isfile(nmeaClass) && exist('nmea.Message', 'class') == 8;
end
