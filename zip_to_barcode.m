function zip_to_barcode(zipPath, outputImagePath, moduleSize, nsym)
% ZIP_TO_BARCODE  Encode a zip file into a printable 2D barcode image,
% protected by Reed-Solomon error correction via the Communications Toolbox.
%
%   zip_to_barcode(zipPath, outputImagePath, moduleSize, nsym)
%
%   Inputs:
%     zipPath         - path to the .zip file to encode
%     outputImagePath - path for the output PNG (e.g. 'barcode.png')
%     moduleSize      - (optional) pixels per data module (default 8)
%     nsym            - (optional) RS parity symbols per block
%                       (default 32, corrects up to 16 byte errors/block)
%
%   Requires: Communications Toolbox (rsenc, gf).
%
%   RS parameters:
%     m = 8 bits/symbol, primitive polynomial = 285 (default for GF(2^8))
%     narrow-sense generator (fcr = 1), systematic, parity at end.
%     Full-length codeword n = 255, message length k = 255 - nsym.
%     The final (short) block uses a shortened RS code of length
%     (remaining_bytes + nsym), which rsenc/rsdec handle natively.
%
%   Stream layout on the barcode:
%     [16-byte meta header | RS-encoded inner stream]
%   meta header = 4 copies of [nsym | innerLen_hi | innerLen_mid | innerLen_lo]
%                 (majority vote at decode to survive header damage)
%   inner stream (pre-RS) = [8-byte len BE | payload | 4-byte CRC32 BE]

    if nargin < 3 || isempty(moduleSize), moduleSize = 8;  end
    if nargin < 4 || isempty(nsym),       nsym       = 32; end
    if nsym < 2 || nsym > 254
        error('nsym must be in [2, 254].');
    end

    % ---- 1. Read payload ---------------------------------------------
    fid = fopen(zipPath, 'rb');
    if fid < 0, error('Could not open file: %s', zipPath); end
    payload = fread(fid, inf, 'uint8=>uint8');
    fclose(fid);
    payload = payload(:);
    nBytes = numel(payload);
    fprintf('Read %d bytes from %s\n', nBytes, zipPath);

    % ---- 2. Inner stream: [len64 | payload | crc32] ------------------
    lenBytes = typecast(swapbytes(uint64(nBytes)), 'uint8');
    crc      = local_crc32(payload);
    crcBytes = typecast(swapbytes(crc), 'uint8');
    innerStream = [lenBytes(:); payload; crcBytes(:)];
    innerLen = numel(innerStream);
    fprintf('Inner stream: %d bytes\n', innerLen);

    % ---- 3. RS encode, block by block, with shortened last block -----
    n_full = 255;
    k_full = 255 - nsym;
    nBlocks = ceil(innerLen / k_full);
    lastK   = innerLen - (nBlocks - 1) * k_full;
    rsLen   = (nBlocks - 1) * n_full + (lastK + nsym);
    rsStream = zeros(rsLen, 1, 'uint8');

    % Strategy: always use full-length RS(255, k_full) over GF(2^8).
    % For the final short block, prepend (k_full - lastK) zeros to the
    % message, encode, then drop those leading zeros from the codeword.
    % Because RS is systematic and linear, a zero-prefixed message
    % produces a zero-prefixed codeword, so stripping is safe and
    % lossless. At decode time the decoder re-prepends the zeros.
    inPos = 1; outPos = 1;
    for b = 1:nBlocks
        if b < nBlocks
            thisK = k_full;
        else
            thisK = lastK;
        end
        msgBytes = innerStream(inPos : inPos + thisK - 1);
        % Zero-pad at the FRONT up to k_full, encode as full RS(255,k_full),
        % then strip the same number of zeros from the front of the codeword.
        padLen = k_full - thisK;
        paddedMsg = [zeros(padLen, 1, 'uint8'); msgBytes(:)];
        msg_gf  = gf(double(paddedMsg(:).'), 8);       % 1 x k_full, GF(2^8)
        code_gf = rsenc(msg_gf, n_full, k_full);       % 1 x 255
        code_bytes = uint8(code_gf.x);
        code_stripped = code_bytes(padLen + 1 : end);  % 1 x (thisK + nsym)
        thisN = thisK + nsym;
        rsStream(outPos : outPos + thisN - 1) = code_stripped(:);
        inPos  = inPos  + thisK;
        outPos = outPos + thisN;
    end
    fprintf('RS-encoded: %d bytes (nsym=%d, %d blocks, overhead %.1f%%)\n', ...
            rsLen, nsym, nBlocks, 100*(rsLen - innerLen) / innerLen);

    % ---- 4. Meta header (16 bytes = 4x 4-byte meta) ------------------
    if innerLen >= 2^24
        error('Inner stream too large (>= 16 MB).');
    end
    meta = uint8([nsym;
                  bitand(bitshift(int32(innerLen), -16), 255);
                  bitand(bitshift(int32(innerLen),  -8), 255);
                  bitand(int32(innerLen), 255)]);
    metaBlock = repmat(meta, 4, 1);

    fullStream = [metaBlock; rsStream];

    % ---- 5. Bit-pack and lay out in square grid ----------------------
    bits = local_bytesToBits(fullStream);
    nBits = numel(bits);
    N = ceil(sqrt(nBits)) + 2;
    while (N - 2)^2 < nBits
        N = N + 1;
    end
    fprintf('Grid: %dx%d modules, %d bits total\n', N, N, nBits);

    grid = zeros(N, N, 'uint8');
    grid(:, 1)     = 1;                       % solid left finder
    grid(end, :)   = 1;                       % solid bottom finder
    grid(1, :)     = mod(0:N-1, 2);           % top timing pattern
    grid(:, end)   = mod((0:N-1)', 2);        % right timing pattern
    grid(1, 1)     = 1;
    grid(end, end) = 1;
    grid(1, end)   = 1;

    bitIdx = 1;
    for r = 2:N-1
        for c = 2:N-1
            if bitIdx <= nBits
                grid(r, c) = bits(bitIdx);
                bitIdx = bitIdx + 1;
            else
                grid(r, c) = mod(r + c, 2);
            end
        end
    end

    % Upscale, add quiet zone, write PNG
    img = kron(grid, ones(moduleSize, moduleSize, 'uint8'));
    img = uint8(255 * (1 - img));
    quiet = 4 * moduleSize;
    [h, w] = size(img);
    framed = 255 * ones(h + 2*quiet, w + 2*quiet, 'uint8');
    framed(quiet+1:quiet+h, quiet+1:quiet+w) = img;

    % Force 8-bit grayscale output. Some imwrite backends (notably
    % Octave's) detect that the array has only 0/255 values and save
    % a 1-bit logical PNG, which imread then returns as a `logical`
    % array where true = white -- an inversion relative to the uint8
    % convention. Nudging one pixel in the quiet zone to 254 keeps
    % the file 8-bit without any visible change, portably across
    % MATLAB and Octave.
    framed(1, 1) = 254;
    imwrite(framed, outputImagePath);
    fprintf('Saved barcode (%dx%d px) to %s\n', ...
            size(framed, 2), size(framed, 1), outputImagePath);
end

% ======================================================================
% Pack uint8 bytes into bit vector (MSB first)
% ======================================================================
function bits = local_bytesToBits(bytes)
    bytes = uint8(bytes(:));
    n = numel(bytes);
    bits = zeros(8*n, 1, 'uint8');
    for k = 0:7
        bits(k+1:8:end) = bitget(bytes, 8 - k);
    end
end

% ======================================================================
% CRC-32 (IEEE 802.3), returns uint32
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
