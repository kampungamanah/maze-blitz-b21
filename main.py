"""64-Maze Blitz solver: exact shortest path (S -> E) for a batch of grid mazes.

Reads the batch from the single .in file in the input directory
($MAKEFUN_INPUT_DIR, else /input) and writes one answer per maze to the
matching .out file in the output directory ($MAKEFUN_OUTPUT_DIR, else
/output): the minimum number of 4-directional steps, or -1 if unreachable.

Per maze, cheap exact shortcuts run first, gated by a sampled wall
density (three spread rows):

* A monotone greedy walk in straight runs, then a capped monotone DFS
  with backtracking. Any monotone S->E path has length equal to the
  Manhattan distance, which no path can beat, so finding one settles
  the maze without a search.
* A bounded flood from E: if E's reachable pocket exhausts within 48
  cells without reaching S, the answer is -1.

Mazes that survive the shortcuts go to one of two exact engines, chosen
by junction density (the share of open cells with 3+ open neighbours,
computed with a handful of bigint operations):

* Bit-parallel bidirectional BFS (fan-out mazes: open grids, random
  walls, rooms, caves). Open cells are packed into one Python int;
  expanding a whole BFS level is four bigint shifts + OR/AND in C.
  The smaller frontier expands first; the first level whose new cells
  meet the other frontier gives the exact optimum.
* Corridor Dijkstra (corridor mazes: perfect, serpentine, spiral).
  Junctions plus S and E become graph nodes; degree-2 chains between
  them collapse into weighted edges walked on demand. Bidirectional
  Dijkstra over a few hundred nodes replaces per-cell BFS over
  thousands of corridor cells.

All engines are exact, so every choice above only affects speed.
"""

import os
import sys

# '#' -> '0', '.', 'S', 'E' -> '1' so a row can be read as a binary number.
_BITS = bytes.maketrans(b"#.SE", b"0111")
# '.', 'S', 'E' -> 0 so a padded grid marks open cells with 0 (walls stay 35).
_NORM = bytes.maketrans(b".SE", b"\x00\x00\x00")
# Set-bit positions per byte value, for enumerating junction bits.
_BYTE_BITS = [tuple(b for b in range(8) if v >> b & 1) for v in range(256)]


def _greedy(rows, sr, sc, er, ec):
    """Walk toward E taking only Manhattan-reducing steps. True if E reached.

    Advances in straight runs: at each run boundary the direction whose
    next cell keeps an onward move (or the longer remaining axis) wins.
    """
    dr = (er > sr) - (er < sr)
    dc = (ec > sc) - (ec < sc)
    r = sr
    c = sc
    while r != er or c != ec:
        row = rows[r]
        h_ok = c != ec and row[c + dc] != 35
        v_ok = False
        if r != er:
            rowd = rows[r + dr]
            v_ok = rowd[c] != 35
        if h_ok and v_ok:
            diag = rowd[c + dc] != 35
            h_good = diag or (c + dc != ec and row[c + 2 * dc] != 35)
            v_good = diag or (r + dr != er and rows[r + 2 * dr][c] != 35)
            if h_good != v_good:
                h_first = h_good
            else:
                h_first = (ec - c) * dc >= (er - r) * dr
        elif h_ok:
            h_first = True
        elif v_ok:
            h_first = False
        else:
            return False
        if h_first:
            while True:
                c += dc
                if c == ec or row[c + dc] == 35:
                    break
                if r != er and rowd[c] != 35 and rowd[c + dc] == 35 and (
                        c + dc == ec or row[c + 2 * dc] == 35):
                    break
        else:
            while True:
                r += dr
                if r == er or rows[r + dr][c] == 35:
                    break
                row = rows[r]
                if c != ec and row[c + dc] != 35 and (
                        rows[r + dr][c + dc] == 35
                        and (r + dr == er or rows[r + 2 * dr][c] == 35)):
                    break
    return True


def _e_pocket(rows, r_count, c_count, sr, sc, er, ec):
    """True if E's reachable pocket (<=48 cells) exhausts without S."""
    seen = bytearray(r_count * c_count)
    start = er * c_count + ec
    goal = sr * c_count + sc
    seen[start] = 1
    stack = [start]
    pop = stack.pop
    append = stack.append
    pops = 0
    while stack:
        u = pop()
        pops += 1
        if pops > 48 or u == goal:
            return False
        r, c = divmod(u, c_count)
        row = rows[r]
        if c + 1 < c_count and row[c + 1] != 35 and not seen[u + 1]:
            seen[u + 1] = 1
            append(u + 1)
        if c > 0 and row[c - 1] != 35 and not seen[u - 1]:
            seen[u - 1] = 1
            append(u - 1)
        if r + 1 < r_count and rows[r + 1][c] != 35 and not seen[u + c_count]:
            seen[u + c_count] = 1
            append(u + c_count)
        if r > 0 and rows[r - 1][c] != 35 and not seen[u - c_count]:
            seen[u - c_count] = 1
            append(u - c_count)
    return True


def _monotone(rows, r_count, c_count, sr, sc, er, ec, cap):
    """Monotone DFS with backtracking. Manhattan distance or None.

    Explores only Manhattan-reducing moves, preferring the branch that
    keeps an onward move (then the longer remaining axis). Gives up
    after `cap` pops so a missing monotone path costs bounded time.
    """
    dr = (er > sr) - (er < sr)
    dc = (ec > sc) - (ec < sc)
    dist = abs(er - sr) + abs(ec - sc)
    seen = bytearray(r_count * c_count)
    start = sr * c_count + sc
    goal = er * c_count + ec
    seen[start] = 1
    stack = [start]
    pop = stack.pop
    append = stack.append
    drc = dr * c_count
    pops = 0
    while stack:
        u = pop()
        pops += 1
        if pops > cap:
            return None
        r, c = divmod(u, c_count)
        row = rows[r]
        h = v = -1
        if c != ec and row[c + dc] != 35:
            h = u + dc
            if h == goal:
                return dist
            if seen[h]:
                h = -1
        if r != er:
            rowd = rows[r + dr]
            if rowd[c] != 35:
                v = u + drc
                if v == goal:
                    return dist
                if seen[v]:
                    v = -1
        if h >= 0 and v >= 0:
            diag = rowd[c + dc] != 35
            h_good = diag or (c + dc != ec and row[c + 2 * dc] != 35)
            v_good = diag or (r + dr != er and rows[r + 2 * dr][c] != 35)
            h_first = h_good if h_good != v_good else (
                (ec - c) * dc >= (er - r) * dr)
            seen[h] = 1
            seen[v] = 1
            if h_first:
                append(v)
                append(h)
            else:
                append(h)
                append(v)
        elif h >= 0:
            seen[h] = 1
            append(h)
        elif v >= 0:
            seen[v] = 1
            append(v)
    return None


def _bitset_bfs(open_bits, width, s_bit, e_bit, manhattan):
    """Bidirectional bit-parallel BFS over a prebuilt open-cell bitset.

    Each side's frontier is the exact set of cells at its current BFS
    depth, and each side expands over all open cells it has not visited
    itself. The first expansion whose new frontier touches the other
    frontier therefore yields da+1+db equal to the true distance: the
    shortest path's cell at that depth lies in both frontiers, and no
    earlier expansion can touch. Frontier sizes are tracked with one
    bit_count per level so the smaller side always expands next.
    """
    fa = s_bit
    fb = e_bit
    ava = open_bits & ~fa
    avb = open_bits & ~fb
    da = db = 0
    ca = cb = 1
    while True:
        if cb < ca:
            fa, fb = fb, fa
            ava, avb = avb, ava
            da, db = db, da
            ca, cb = cb, ca
        nxt = ((fa << 1) | (fa >> 1) | (fa << width) | (fa >> width)) & ava
        # A meeting needs da+1+db >= manhattan; skip the test before that.
        if da + db >= manhattan - 1 and nxt & fb:
            return da + 1 + db
        if not nxt:
            return -1
        ava ^= nxt
        fa = nxt
        da += 1
        ca = nxt.bit_count()


def _corridor(grid, width, start, goal, junction_cells):
    """Bidirectional Dijkstra over junctions; corridors are weighted edges.

    Nodes are S, E and every junction cell. Settling a node walks each
    incident corridor (degree-2 chain) once, relaxing the far node with
    the corridor length. A corridor already walked by either side is
    skipped: the meeting candidate through it is dominated by the node
    candidate at its far endpoint. Search stops when the two heap tops
    sum to at least the best meeting candidate found. Grid cells hold
    0 (open), 35 (wall) or 3 (node); only corridor entry cells carry a
    walked mark, which is all the skip test ever reads.
    """
    import heapq
    heappop = heapq.heappop
    heappush = heapq.heappush
    node_pos = [start, goal]
    id_map = [-1] * len(grid)
    id_map[start] = 0
    id_map[goal] = 1
    for idx in junction_cells:
        if id_map[idx] < 0:
            id_map[idx] = len(node_pos)
            node_pos.append(idx)
    for idx in node_pos:
        grid[idx] = 3
    nn = len(node_pos)
    inf = 1 << 30
    dist_a = [inf] * nn
    dist_b = [inf] * nn
    dist_a[0] = 0
    dist_b[1] = 0
    done_a = bytearray(nn)
    done_b = bytearray(nn)
    walked_a = bytearray(len(grid))
    walked_b = bytearray(len(grid))
    heap_a = [(0, 0)]
    heap_b = [(0, 1)]
    best = inf
    while True:
        while heap_a and done_a[heap_a[0][1]]:
            heappop(heap_a)
        while heap_b and done_b[heap_b[0][1]]:
            heappop(heap_b)
        if not heap_a or not heap_b:
            break
        if heap_a[0][0] + heap_b[0][0] >= best:
            break
        if heap_a[0][0] <= heap_b[0][0]:
            d, u = heappop(heap_a)
            done_a[u] = 1
            dist_s, dist_o = dist_a, dist_b
            walked_s, walked_o = walked_a, walked_b
            heap_s = heap_a
        else:
            d, u = heappop(heap_b)
            done_b[u] = 1
            dist_s, dist_o = dist_b, dist_a
            walked_s, walked_o = walked_b, walked_a
            heap_s = heap_b
        cand = d + dist_o[u]
        if cand < best:
            best = cand
        u_idx = node_pos[u]
        for step in (1, -1, width, -width):
            v = u_idx + step
            g = grid[v]
            if g == 35:
                continue
            if g == 3:
                w = id_map[v]
                nd = d + 1
            elif not walked_s[v] and not walked_o[v]:
                walked_s[v] = 1
                cur = v
                travel = step
                steps = 1
                w_idx = -1
                while True:
                    while True:
                        n = cur + travel
                        g = grid[n]
                        if g == 0:
                            cur = n
                            steps += 1
                            continue
                        break
                    if g == 3:
                        walked_s[cur] = 1
                        w_idx = n
                        steps += 1
                        break
                    if travel == 1 or travel == -1:
                        t1 = width
                        t2 = -width
                    else:
                        t1 = 1
                        t2 = -1
                    n = cur + t1
                    g = grid[n]
                    if g == 3:
                        walked_s[cur] = 1
                        w_idx = n
                        steps += 1
                        break
                    if g == 0:
                        cur = n
                        travel = t1
                        steps += 1
                        continue
                    n = cur + t2
                    g = grid[n]
                    if g == 3:
                        walked_s[cur] = 1
                        w_idx = n
                        steps += 1
                        break
                    if g == 0:
                        cur = n
                        travel = t2
                        steps += 1
                        continue
                    break
                if w_idx < 0:
                    continue
                w = id_map[w_idx]
                nd = d + steps
            else:
                continue
            if nd < dist_s[w]:
                dist_s[w] = nd
                heappush(heap_s, (nd, w))
            cand = nd + dist_o[w]
            if cand < best:
                best = cand
    return best if best < inf else -1


def solve_maze(rows, r_count, c_count):
    """Return the exact S->E distance for one maze (rows of bytes)."""
    joined = b"".join(rows)
    si = joined.find(b"S")
    ei = joined.find(b"E")
    sr, sc = divmod(si, c_count)
    er, ec = divmod(ei, c_count)
    manhattan = abs(er - sr) + abs(ec - sc)
    if manhattan == 1:
        return 1
    cells = r_count * c_count
    # Sampled wall density (3 spread rows) gates the shortcuts below;
    # the gates only trade shortcut time against engine time.
    sample = (rows[0].count(35) + rows[r_count // 2].count(35)
              + rows[r_count - 1].count(35))
    sample_cells = 3 * c_count
    sparse = sample * 100 < sample_cells * 3
    big = cells > 3000
    if not big or sparse:
        if _greedy(rows, sr, sc, er, ec):
            return manhattan
    if big and manhattan > 30 and (
            sparse
            or (sample * 4 >= sample_cells
                and sample * 100 < sample_cells * 48)):
        if _e_pocket(rows, r_count, c_count, sr, sc, er, ec):
            return -1
    if big:
        # DFS slack: mid-density mazes backtrack furthest before a
        # monotone path shows up; sparse/dense ones resolve quickly.
        if sample * 100 < sample_cells * 6 or sample * 5 >= sample_cells * 2:
            slack = 40
        else:
            slack = 110
        ans = _monotone(rows, r_count, c_count, sr, sc, er, ec,
                        manhattan + slack)
        if ans is not None:
            return ans
    # Build the open-cell bitset (one bit per cell, wall-padded columns)
    # in a single base-2 parse; int() puts the first row at the most
    # significant end, so bit (r, c) sits at top - (r*width + 1 + c).
    width = c_count + 2
    tb = joined.translate(_BITS)
    parts = [b"0" + tb[i:i + c_count] + b"0"
             for i in range(0, cells, c_count)]
    open_bits = int(b"".join(parts), 2)
    open_cells = open_bits.bit_count()
    n1 = open_bits << 1
    n2 = open_bits >> 1
    n3 = open_bits << width
    n4 = open_bits >> width
    junction_bits = open_bits & (((n1 & n2) & (n3 | n4))
                                 | ((n3 & n4) & (n1 | n2)))
    junctions = junction_bits.bit_count()
    top = r_count * width - 1
    if junctions * 100 < open_cells * 14:
        # Corridor maze: build the padded grid and enumerate junctions.
        # Byte-scan enumeration beats lowest-set-bit extraction once
        # junctions are numerous (each bigint op spans the whole maze).
        tr = joined.translate(_NORM)
        pad = b"#" * width
        gparts = [pad]
        gparts += [b"#" + tr[i:i + c_count] + b"#"
                   for i in range(0, cells, c_count)]
        gparts.append(pad)
        grid = bytearray(b"".join(gparts))
        junction_cells = []
        append = junction_cells.append
        if junctions >= 60:
            jb_bytes = junction_bits.to_bytes((top + 8) // 8, "little")
            for i, val in enumerate(jb_bytes):
                if val:
                    base = i << 3
                    for bit in _BYTE_BITS[val]:
                        r, rem = divmod(top - base - bit, width)
                        append((r + 1) * width + rem)
        elif junctions:
            bits = junction_bits
            while bits:
                lsb = bits & -bits
                p = lsb.bit_length() - 1
                bits ^= lsb
                r, rem = divmod(top - p, width)
                append((r + 1) * width + rem)
        return _corridor(grid, width, (sr + 1) * width + 1 + sc,
                         (er + 1) * width + 1 + ec, junction_cells)
    s_bit = 1 << (top - (sr * width + 1 + sc))
    e_bit = 1 << (top - (er * width + 1 + ec))
    return _bitset_bfs(open_bits, width, s_bit, e_bit, manhattan)


def solve_batch(data):
    """Parse one batch (bytes) and return the list of answer strings."""
    if data.startswith(b"\xef\xbb\xbf"):
        data = data[3:]
    toks = data.split()
    if not toks:
        return []
    total = int(toks[0])
    idx = 1
    answers = []
    for _ in range(total):
        r_count = int(toks[idx])
        c_count = int(toks[idx + 1])
        idx += 2
        rows = toks[idx:idx + r_count]
        idx += r_count
        answers.append(str(solve_maze(rows, r_count, c_count)))
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if not names:
        # Local sample check only: grading always mounts an input file.
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.write("\n".join(solve_batch(data)) + "\n")
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(names):
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        answers = solve_batch(data)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="ascii", newline="\n") as fh:
            fh.write("\n".join(answers) + ("\n" if answers else ""))


if __name__ == "__main__":
    main()
