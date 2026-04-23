function encode_paper(inputPath, outputPath)
% ENCODE_PAPER  Encode a file to a printable Base32 text file with RS parity.
%
%   encode_paper(inputPath, outputPath)
%
%   Each printed line encodes 64 data bytes + 16 RS parity bytes, producing
%   128 Base32 characters plus a CRC16 tag. RS can correct up to 8 byte
%   errors per line on decode.
%

    arguments
        inputPath (1,:) char
        outputPath (1,:) char
    end

    DATA_BYTES = 64;
    PARITY     = 16;

    % ---------- 1. Read file ----------
    fid = fopen(inputPath, 'rb');
    if fid < 0, error('Cannot open %s', inputPath); end
    data = fread(fid, Inf, 'uint8=>uint8');
    fclose(fid);
    data = data(:);
    sz = numel(data);

    % ---------- 2. Chunk + RS encode each chunk ----------
    rsEnc = comm.RSEncoder('CodewordLength', 255, 'MessageLength', 255 - PARITY, ...
                           'ShortMessageLength', DATA_BYTES, 'BitInput', false);

    nLines = ceil(sz / DATA_BYTES);
    b32Lines = cell(nLines, 1);

    for i = 1:nLines
        startIdx = (i-1)*DATA_BYTES + 1;
        endIdx   = min(i*DATA_BYTES, sz);
        chunk    = data(startIdx:endIdx);

        % Last chunk may be short; RS encoder handles short messages via
        % ShortMessageLength. Update it if this chunk is shorter than the default.
        k = numel(chunk);
        if k ~= rsEnc.ShortMessageLength
            release(rsEnc);
            rsEnc.ShortMessageLength = k;
        end
        codeword = rsEnc(double(chunk));
        b32Lines{i} = base32_encode(uint8(codeword));
    end

    % ---------- 3. Write text file ----------
    [~, name, ext] = fileparts(inputPath);
    fname = [name, ext];

    fid = fopen(outputPath, 'w');
    fprintf(fid, '=== FILE: %s  SIZE: %d  LINES: %d  RS: %d+%d ===\n', ...
            fname, sz, nLines, DATA_BYTES, PARITY);
    for i = 1:nLines
        L = b32Lines{i};
        c = crc16_ccitt(uint8(L));
        fprintf(fid, '%s  [CRC:%04X]\n', L, c);
    end
    fprintf(fid, '=== END ===\n');
    fclose(fid);

    fprintf('Wrote %s: %d lines, %d bytes (+%d parity bytes)\n', ...
            outputPath, nLines, sz, PARITY*nLines);
end

% ========== Helpers ==========

function crc = crc16_ccitt(data)
    crc = uint16(hex2dec('FFFF'));
    poly = uint16(hex2dec('1021'));
    for i = 1:numel(data)
        crc = bitxor(crc, bitshift(uint16(data(i)), 8));
        for j = 1:8
            if bitand(crc, uint16(hex2dec('8000')))
                crc = bitxor(bitshift(crc, 1), poly);
            else
                crc = bitshift(crc, 1);
            end
            crc = bitand(crc, uint16(hex2dec('FFFF')));
        end
    end
end

function s = base32_encode(bytes)
    % RFC 4648 Base32 encoder. Input: uint8 vector. Output: char row vector.
    alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ234567';

    % Try Java path first (Apache Commons Codec ships with most MATLABs)
    try
        encoder = org.apache.commons.codec.binary.Base32();
        s = char(encoder.encodeAsString(bytes(:)'))';
        s = s(:)';
        return
    catch
        % Fall through to pure-MATLAB implementation
    end

    % Pure-MATLAB fallback: pack bits, slice into 5-bit groups, index alphabet.
    bytes = bytes(:)';
    nBytes = numel(bytes);
    padBytesMap = [0, 6, 4, 3, 1];          % = signs per (nBytes mod 5)
    padEquals   = padBytesMap(mod(nBytes,5) + 1);

    % Pad bytes up to multiple of 5
    padBytes = mod(-nBytes, 5);
    bytes = [bytes, zeros(1, padBytes, 'uint8')];

    % Reshape to 5-byte groups and convert to 8-char Base32 groups
    groups = reshape(bytes, 5, [])';           % Nx5
    out = zeros(size(groups,1), 8, 'uint8');
    for r = 1:size(groups,1)
        b = groups(r,:);
        % Treat as 40-bit big-endian value, extract 8 * 5-bit indices
        big = uint64(b(1))*2^32 + uint64(b(2))*2^24 + uint64(b(3))*2^16 + ...
              uint64(b(4))*2^8  + uint64(b(5));
        for k = 1:8
            shift = 5*(8-k);
            idx = double(bitand(bitshift(big, -shift), uint64(31))) + 1;
            out(r,k) = uint8(alphabet(idx));
        end
    end
    s = char(reshape(out', 1, []));

    % Replace tail chars with '=' padding
    if padEquals > 0
        s(end-padEquals+1:end) = '=';
    end
end
