function downloadFile(url, path, options)
% downloadFile Download a file, optionally using an HTTP proxy.
    arguments
        url (1,1) string
        path (1,1) string
        options.Proxy (1,1) string = ""
    end
    try
        if options.Proxy == ""
            websave(path, url, weboptions("Timeout", 60));
        else
            opts = matlab.net.http.HTTPOptions(ProxyURI=matlab.net.URI(options.Proxy), ConnectTimeout=60);
            request = matlab.net.http.RequestMessage;
            consumer = matlab.net.http.io.FileConsumer(path);
            response = request.send(matlab.net.URI(url), opts, consumer);
            if response.StatusCode ~= matlab.net.http.StatusCode.OK
                error("HTTP status %s", string(response.StatusCode));
            end
        end
    catch ME
        error("emk:setup:downloadFile:failed", "Download failed: %s", ME.message);
    end
end
