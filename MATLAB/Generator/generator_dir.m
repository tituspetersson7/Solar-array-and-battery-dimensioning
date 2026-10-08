function d = generator_dir()
%GENERATOR_DIR  Absolute path of the Generator folder, which holds cache/ and figures/.
%   Any function can call this to find the cache and figure folders
%   without assuming anything about the current working directory.
d = fileparts(mfilename('fullpath'));
end
