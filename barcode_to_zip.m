function barcode_to_zip(imagePath, outputZipPath)
% BARCODE_TO_ZIP  Decode a 2D barcode image produced by zip_to_barcode
% back into its original zip file, correcting errors via Reed-Solomon.
%
%   barcode_to_zip(imagePath, outputZipPath)
%
    % ---- 1. Load, binarize, crop quiet zone --------------------------
    % Load the image. Handle grayscale (uint8), RGB, logical, and
    % palette-indexed PNGs. Some imwrite paths in Octave/MATLAB save
    % 1-bit images as indexed or logical, which would otherwise confuse
    % the black-pixel test below.
    [img, map] = imread(imagePath);
    if ~isempty(map)
        % Indexed image: convert palette indices into grayscale values.
        img = uint8(round(255 * ind2gray(img, map)));
    elseif islogical(img)
        % Binary image: true = white in PNG convention, so invert to
        % match the uint8 case where 0 = black, 255 = white.
        img = uint8(img) * 255;
    elseif ndims(img) == 3
        img = uint8(mean(img, 3));
    else
        img = uint8(img);
    end
    bw = img < 128;

    % Sanity check: a real barcode image is never all-black.
    if all(bw(:))
        error(['Image appears to be entirely black after thresholding. ' ...
               'Check that the PNG was saved correctly (grayscale or ' ...
               'RGB, not inverted).']);
    end
    if ~any(bw(:))
        error('Image appears to be entirely white; no barcode content.');
    end

    colHas = any(bw, 1); rowHas = any(bw, 2);
    c1 = find(colHas, 1, 'first');  c2 = find(colHas, 1, 'last');
    r1 = find(rowHas, 1, 'first');  r2 = find(rowHas, 1, 'last');
    if isempty(c1) || isempty(r1)
        error('No barcode content found in image.');
    end
    bw = bw(r1:r2, c1:c2);
    [H, W] = size(bw);

    % ---- 2. Module size from solid bottom finder bar -----------------
    midCol  = round(W / 2);
    botRun = 0;
    for y = H:-1:1
        if bw(y, midCol), botRun = botRun + 1; else, break; end
    end
    midRow = round(H / 2);
    leftRun = 0;
    for x = 1:W
        if bw(midRow, x), leftRun = leftRun + 1; else, break; end
    end
    if botRun >= 1
        moduleSize = min(leftRun, botRun);
    else
        moduleSize = leftRun;
    end

    % Another sanity check: a 1-module grid means something went wrong
    % with detection. Real symbols have at least a few dozen modules.
    estimatedN = round((H + W) / (2 * max(moduleSize, 1)));
    if estimatedN < 8
        error(['Module-size detection failed (got moduleSize=%d, ' ...
               'grid=%dx%d). This usually means the image is ' ...
               'mostly-black, inverted, or the quiet zone is missing.'], ...
               moduleSize, estimatedN, estimatedN);
    end
    if moduleSize < 1
        error('Could not detect module size.');
    end
    fprintf('moduleSize = %d px\n', moduleSize);
    N = round((H + W) / (2 * moduleSize));
    fprintf('grid = %dx%d modules\n', N, N);

    % ---- 3. Sample each module at its center -------------------------
    grid = zeros(N, N, 'uint8');
    for r = 1:N
        for c = 1:N
            y = max(1, min(H, round((r - 0.5) * moduleSize)));
            x = max(1, min(W, round((c - 0.5) * moduleSize)));
            grid(r, c) = bw(y, x);
        end
    end

    % ---- 4. Extract data area bits, pack into bytes ------------------
    dataArea = grid(2:N-1, 2:N-1);
    bits = reshape(dataArea', [], 1);
    nFullBytes = floor(numel(bits) / 8);
    bits = bits(1:nFullBytes * 8);
    allBytes = local_bitsToBytes(bits);

    % ---- 5. Parse meta header with 4-copy majority vote --------------
    if numel(allBytes) < 16
        error('Decoded stream too short for meta header.');
    end
    metaCopies = reshape(allBytes(1:16), 4, 4);   % columns = copies
    meta = zeros(4, 1, 'uint8');
    for i = 1:4
        m = uint8(0);
        for b = 0:7
            s = 0;
            for kcol = 1:4
                s = s + double(bitget(metaCopies(i, kcol), b + 1));
            end
            if s >= 3
                m = bitor(m, bitshift(uint8(1), b));
            elseif s == 2 && bitget(metaCopies(i, 1), b + 1)
                m = bitor(m, bitshift(uint8(1), b));
            end
        end
        meta(i) = m;
    end
    nsym     = double(meta(1));
    innerLen = double(meta(2)) * 65536 + double(meta(3)) * 256 + double(meta(4));
    fprintf('meta: nsym=%d, innerLen=%d\n', nsym, innerLen);
    if nsym < 2 || nsym > 254
        error('Meta header invalid: nsym=%d', nsym);
    end

    % ---- 6. RS decode block by block ---------------------------------
    n_full   = 255;
    k_full   = 255 - nsym;
    nBlocks  = ceil(innerLen / k_full);
    lastK    = innerLen - (nBlocks - 1) * k_full;
    rsLen    = (nBlocks - 1) * n_full + (lastK + nsym);
    if numel(allBytes) < 16 + rsLen
        error('Not enough bytes: have %d after meta, need %d.', ...
              numel(allBytes) - 16, rsLen);
    end
    rsStream = allBytes(17 : 16 + rsLen);

    innerStream = zeros(innerLen, 1, 'uint8');
    inPos = 1; outPos = 1;
    totalCorrected = 0;
    anyFailure = false;
    for b = 1:nBlocks
        if b < nBlocks
            thisK = k_full;
        else
            thisK = lastK;
        end
        thisN = thisK + nsym;
        chunk = rsStream(inPos : inPos + thisN - 1);
        % Zero-pad at the FRONT up to the full codeword length,
        % decode as standard RS(255, k_full), then drop the pad from the
        % decoded message. Mirrors the encoder's padding step.
        padLen = k_full - thisK;
        paddedChunk = [zeros(padLen, 1, 'uint8'); chunk(:)];    % 255x1
        code_gf = gf(double(paddedChunk(:).'), 8);
        [dec_gf, cnumerr] = rsdec(code_gf, n_full, k_full);
        decBytes = uint8(dec_gf.x);                             % 1 x k_full
        decStripped = decBytes(padLen + 1 : end);               % 1 x thisK
        innerStream(outPos : outPos + thisK - 1) = decStripped(:);
        if cnumerr < 0
            anyFailure = true;
            warning('Block %d: RS decode failed (uncorrectable).', b);
        else
            totalCorrected = totalCorrected + double(cnumerr);
        end
        inPos  = inPos  + thisN;
        outPos = outPos + thisK;
    end
    fprintf('RS corrected %d byte errors across %d blocks\n', ...
            totalCorrected, nBlocks);
    if anyFailure
        warning('At least one block was uncorrectable; CRC check will reveal damage.');
    end

    % ---- 7. Parse inner stream ---------------------------------------
    if numel(innerStream) < 12
        error('Recovered inner stream too short.');
    end
    nBytes = double(swapbytes(typecast(uint8(innerStream(1:8)), 'uint64')));
    if numel(innerStream) < 8 + nBytes + 4
        error('Inner stream shorter than header claims (%d < %d).', ...
              numel(innerStream), 8 + nBytes + 4);
    end
    payload   = innerStream(9 : 8 + nBytes);
    crcBytes  = innerStream(8 + nBytes + 1 : 8 + nBytes + 4);
    storedCrc = swapbytes(typecast(uint8(crcBytes), 'uint32'));
    computedCrc = local_crc32(payload);
    if storedCrc ~= computedCrc
        warning(['CRC mismatch! stored=0x%08X computed=0x%08X. ' ...
                 'Recovery failed beyond RS capacity.'], ...
                storedCrc, computedCrc);
    else
        fprintf('CRC-32 OK (0x%08X)\n', storedCrc);
    end

    % ---- 8. Write recovered zip --------------------------------------
    fid = fopen(outputZipPath, 'wb');
    if fid < 0, error('Could not open output: %s', outputZipPath); end
    fwrite(fid, payload, 'uint8');
    fclose(fid);
    fprintf('Recovered zip written to %s (%d bytes)\n', ...
            outputZipPath, numel(payload));
end

% ======================================================================
% Unpack bits (MSB first) back into bytes
% ======================================================================
function bytes = local_bitsToBytes(bits)
    bits = uint8(bits(:));
    n = floor(numel(bits) / 8);
    bytes = zeros(n, 1, 'uint8');
    for k = 0:7
        bytes = bitor(bytes, bitshift(bits(k+1:8:8*n), 7 - k));
    end
end

% ======================================================================
% CRC-32
% ======================================================================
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
