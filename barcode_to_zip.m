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
    % Adaptive threshold: for scanned images the darkest pixels are no
    % longer at 0 and the lightest aren't 255, so a fixed threshold at
    % 128 can misclassify. Use the midpoint between min and max of the
    % central 90% of the image (trim extremes to avoid outlier pixels).
    vals = sort(img(:));
    lo = vals(max(1, round(numel(vals) * 0.05)));
    hi = vals(min(numel(vals), round(numel(vals) * 0.95)));
    thresh = (double(lo) + double(hi)) / 2;
    bw = img < thresh;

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

    % ---- 2. Determine grid dimensions -------------------------------
    % Count modules directly by examining the top and right timing
    % patterns, which alternate black/white every module. This is more
    % robust than measuring the thickness of the finder bars, which can
    % be distorted by scanning, printing, or adjacent black data modules.
    %
    % Approach: take a thin strip adjacent to the edge, compute a
    % majority-vote binary vector, run-length encode it, drop the first
    % and last runs if they are much shorter than the median run length
    % (edge-effect artifacts from cropping), and count the remaining
    % transitions. For a symbol of N modules the result is N-2
    % transitions (the corner-fix merges two modules at one end).
    topBandH = max(3, round(H * 0.01));
    topBand  = bw(1:topBandH, :);
    topVec   = mean(double(topBand), 1) > 0.5;
    N_top    = countTimingModules(topVec);

    rightBandW = max(3, round(W * 0.01));
    rightBand  = bw(:, end-rightBandW+1:end);
    rightVec   = mean(double(rightBand), 2) > 0.5;
    N_right    = countTimingModules(rightVec(:)');

    N = max(N_top, N_right);
    fprintf('timing: top -> N=%d, right -> N=%d, chosen N=%d\n', ...
            N_top, N_right, N);

    if N < 8
        error(['Module grid detection failed (N=%d). Make sure the ' ...
               'image is axis-aligned, un-inverted, and has a quiet ' ...
               'zone around the barcode.'], N);
    end

    % Fractional module size (do not round; we'll use doubles when sampling)
    modH = H / N;
    modW = W / N;
    fprintf('moduleSize ~= %.2f x %.2f px, grid = %dx%d\n', modW, modH, N, N);

    % ---- 3. Sample each module, averaging a small region --------------
    % For pristine images a single center sample is fine, but for scans
    % we average a small square around the module center to suppress
    % isolated noise pixels. Sample region = half the module, at least 1 px.
    grid = zeros(N, N, 'uint8');
    sampleHalf = max(0, floor(min(modH, modW) / 4));
    for r = 1:N
        cy = round((r - 0.5) * modH);
        for c = 1:N
            cx = round((c - 0.5) * modW);
            y0 = max(1, cy - sampleHalf); y1 = min(H, cy + sampleHalf);
            x0 = max(1, cx - sampleHalf); x1 = min(W, cx + sampleHalf);
            patch = bw(y0:y1, x0:x1);
            grid(r, c) = mean(patch(:)) > 0.5;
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

% =====================================================================
% Count modules in an alternating timing-pattern vector, robustly.
% The encoder forces the two corner modules of each timing row/col to
% black, which merges the first and last modules into a longer run;
% there are therefore N-2 transitions for a grid of N modules.
% Run-length-encode the vector, drop short runs at the two ends that
% come from cropping inaccuracy, and return transitions + 2.
% =====================================================================
function N = countTimingModules(vec)
    vec = logical(vec(:)');
    if numel(vec) < 4
        N = 0; return;
    end
    % Run-length encode
    idx = [0, find(vec(2:end) ~= vec(1:end-1)), numel(vec)];
    runLens = diff(idx);
    if numel(runLens) < 3
        N = numel(runLens) + 1; return;
    end
    % Typical module length: median of interior runs
    interior = runLens(2:end-1);
    typical = max(1, median(double(interior)));
    % Drop leading/trailing runs that are << typical (edge artifacts)
    minKeep = max(2, typical * 0.4);
    first = 1; last = numel(runLens);
    if runLens(first) < minKeep, first = first + 1; end
    if runLens(last)  < minKeep, last  = last  - 1; end
    goodRuns = last - first + 1;       % number of runs after trimming
    transitions = goodRuns - 1;         % runs = transitions + 1
    N = transitions + 2;                % corner-fix accounts for +2
end
