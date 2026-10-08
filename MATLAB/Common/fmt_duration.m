function s = fmt_duration(t)
%FMT_DURATION  A time in seconds as text: '12.3 min' below an hour, '1.5 h' above.
if t < 3600, s = sprintf('%.1f min', t / 60); else, s = sprintf('%.1f h', t / 3600); end
end
