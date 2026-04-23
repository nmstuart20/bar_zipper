function decode_paper(inputPath, outputPath)
% DECODE_PAPER  Reconstruct original file from a scanned paper backup.
%
%   decode_paper(inputPath, outputPath)
%
%   inputPath can be:
%     - A scanned PDF or image (uses extractText / ocr)
%     - A .txt file (skips OCR; useful for testing)
%   outputPath is where the reconstructed binary file will be written.
%
% Requires: Text Analytics Toolbox (extractText) or Computer Vision Toolbox (ocr).
%
% Lines must appear in the order they were printed. Per-line CRC16 detects
% OCR errors; lines that fail CRC are reported as warnings.

    arguments
        inputPath (1,:) char
        outputPath (1,:) char
    end

    % ---------- 1. Get raw text ----------
    [~, ~, ext] = fileparts(inputPath);
    ext = lower(ext);

    if strcmp(ext, '.txt')
        rawText = fileread(inputPath);
    elseif strcmp(ext, '.pdf')
        rawText = char(extractFileText(inputPath));
    else
        % Image input. Constrain OCR alphabet to what we actually print.
        charset = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ234567=:[]CR';
        img = imread(inputPath);
        if size(img,3) == 3, img = rgb2gray(img); end
        img = imbinarize(img);
        res = ocr(img, 'CharacterSet', charset, 'LayoutAnalysis', 'block');
        rawText = res.Text;
    end

    % ---------- 2. Parse lines ----------
    lines = regexp(rawText, '\r?\n', 'split');
    expectedLineCount = 0;

    % Payload line: BASE32CHARS  [CRC:HHHH]
    % Accept 0/1/8/9 in the payload too — these are OCR errors we'll fix below.
    linePat = '^([A-Z0-9=]+)\s*\[?CRC[:\s]*([0-9A-F]{4})\]?';

    b32Parts = {};
    crcFailures = 0;
    expectedSize = 0;

    for k = 1:numel(lines)
        L = strtrim(lines{k});
        if isempty(L), continue; end

        if startsWith(L, '===')
            lnTok = regexp(L, 'LINES[:\s]+(\d+)', 'tokens', 'once');
            if ~isempty(lnTok), expectedLineCount = str2double(lnTok{1}); end
            szTok = regexp(L, 'SIZE[:\s]+(\d+)', 'tokens', 'once');
            if ~isempty(szTok), expectedSize = str2double(szTok{1}); end
            continue;
        end

        tok = regexp(L, linePat, 'tokens', 'once');
        if isempty(tok), continue; end

        payload  = fix_ocr_confusions(tok{1});   % fix payload only
        crcPrint = uint16(hex2dec(tok{2}));      % CRC hex stays as-is
        crcCalc  = crc16_ccitt(uint8(payload));  % CRC over CORRECTED payload

        if crcCalc ~= crcPrint
            warning('Line %d: CRC mismatch (got %04X, expected %04X). Keeping anyway.', ...
                    numel(b32Parts)+1, crcCalc, crcPrint);
            crcFailures = crcFailures + 1;
        end
        b32Parts{end+1} = payload; %#ok<AGROW>
    end

    if expectedLineCount > 0 && numel(b32Parts) ~= expectedLineCount
        warning('Expected %d lines, recovered %d.', expectedLineCount, numel(b32Parts));
    end

    % ---------- 3. Base32 + Reed-Solomon decode, per line ----------
    % Each line encodes 64 data bytes + 16 RS parity bytes (= 80 bytes = 128 base32 chars).
    % RS can correct up to 8 byte errors per line. Requires Communications Toolbox.
    PARITY = 16;
    rsDec = comm.RSDecoder('CodewordLength', 255, 'MessageLength', 255 - PARITY, ...
                           'ShortMessageLength', 64, 'BitInput', false);
    rsFailures = 0;
    allBytes = uint8([]);
    for i = 1:numel(b32Parts)
        codeword = base32_decode(b32Parts{i});   % 50 bytes (or short for last line)
        % Run RS decoder; returns [message, errCount]. errCount == -1 means uncorrectable.
        k = numel(codeword) - PARITY;
        release(rsDec); rsDec.ShortMessageLength = k;
        [msg, errs] = rsDec(double(codeword(:)));
        if errs < 0
            warning('Line %d: RS uncorrectable (too many errors).', i);
            rsFailures = rsFailures + 1;
            msg = codeword(1:k);  % keep raw data bytes; may be corrupt
        end
        allBytes = [allBytes; uint8(msg(:))]; %#ok<AGROW>
    end
    if expectedSize > 0 && numel(allBytes) >= expectedSize
        allBytes = allBytes(1:expectedSize);   % trim padding on final chunk
    end
    bytes = allBytes;

    % ---------- 4. Write file ----------
    fid = fopen(outputPath, 'wb');
    fwrite(fid, bytes, 'uint8');
    fclose(fid);

    fprintf('Wrote %d bytes to %s\n', numel(bytes), outputPath);
    if crcFailures > 0
        fprintf('INFO: %d line(s) had CRC failures (RS attempted correction).\n', crcFailures);
    end
    if rsFailures > 0
        fprintf('WARNING: %d line(s) were uncorrectable by RS. Output likely corrupted.\n', rsFailures);
    end
end

% ========== Helpers ==========

function s = fix_ocr_confusions(s)
    % Base32 alphabet is A-Z and 2-7. Digits 0, 1, 8, 9 are never valid in a
    % payload, so if OCR emitted one it's almost certainly a misread glyph.
    % Replace on the payload only — never on the CRC hex, where 0/1/8/9 are valid.
    s = strrep(s, '0', 'O');
    s = strrep(s, '1', 'I');
    s = strrep(s, '8', 'B');
    s = strrep(s, '9', 'G');
end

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

function out = base32_decode(s)
    s = upper(s);
    s = regexprep(s, '[^A-Z2-7=]', '');
    alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ234567';

    try
        decoder = org.apache.commons.codec.binary.Base32();
        out = typecast(decoder.decode(uint8(s)), 'uint8');
        return
    catch
        % Fallback: pure MATLAB implementation
    end

    s = strrep(s, '=', '');
    bits = '';
    for i = 1:numel(s)
        idx = strfind(alphabet, s(i)) - 1;
        bits = [bits, dec2bin(idx, 5)]; %#ok<AGROW>
    end
    nBytes = floor(numel(bits) / 8);
    out = zeros(1, nBytes, 'uint8');
    for i = 1:nBytes
        out(i) = uint8(bin2dec(bits((i-1)*8+1 : i*8)));
    end
end
