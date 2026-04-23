function c = local_crc32(data)
    data = uint8(data(:));
    persistent tbl
    if isempty(tbl)
        tbl = zeros(256, 1, 'uint32');
        poly = uint32(hex2dec('EDB88320'));
        for i = 0:255
            r = uint32(i);
            for j = 1:8
                if bitand(r, uint32(1))
                    r = bitxor(bitshift(r, -1), poly);
                else
                    r = bitshift(r, -1);
                end
            end
            tbl(i+1) = r;
        end
    end
    c = uint32(hex2dec('FFFFFFFF'));
    for k = 1:numel(data)
        idx = bitand(bitxor(c, uint32(data(k))), uint32(255)) + 1;
        c = bitxor(bitshift(c, -8), tbl(idx));
    end
    c = bitxor(c, uint32(hex2dec('FFFFFFFF')));
end
