"""64-Maze Blitz solver: exact shortest path (S -> E) for a batch of grid mazes.

Reads the batch from the single .in file in the input directory
($MAKEFUN_INPUT_DIR, else /input) and writes one answer per maze to the
matching .out file in the output directory ($MAKEFUN_OUTPUT_DIR, else
/output): the minimum number of 4-directional steps, or -1 if unreachable.

Algorithm: exact shortest path by breadth-first search, with three engines
chosen per maze by junction density (the share of open cells with 3+ open
neighbours, computed with a handful of bigint ops):

* Bit-parallel bidirectional BFS (fan-out mazes: open grids, random walls,
  rooms, caves). The open cells are packed into one Python int; expanding
  a whole BFS level is four bigint shifts + OR/AND in C, so a level costs
  nearly the same however wide the frontier is. The two frontiers meet
  when their bitsets intersect; the answer is the sum of the two depths.

* Flat-array bidirectional BFS (corridor mazes with junctions, e.g.
  perfect mazes). BFS over a wall-padded bytearray grid with integer cell
  indices; visited state is written into the grid bytes themselves.

* Corridor compression (near-junction-free mazes: serpentine, spiral).
  Degree-2 chains collapse into weighted edges between junctions, S and
  E; a lazy Dijkstra walks each corridor once. A 4,000-step serpentine
  becomes one edge.

Both BFS engines expand the smaller frontier one full level at a time;
the first level that meets the other side yields the exact optimum (the
minimum meeting candidate over the completed level). All engines are
exact, so the choice only affects speed.
"""

import heapq
import os
import sys

# '#' -> '0', '.', 'S', 'E' -> '1' so a row can be read as a binary number.
_BITS = bytes.maketrans(b"#.SE", b"0111")
_WALL = 35  # ord('#')


def solve_bitset(open_bits, width, s_bit, e_bit):
    """Bidirectional bit-parallel BFS over a prebuilt open-cell bitset."""
    front_a = s_bit
    front_b = e_bit
    avail_a = open_bits & ~front_a
    avail_b = open_bits & ~front_b
    depth_a = 0
    depth_b = 0
    while True:
        if front_a & front_b:
            return depth_a + depth_b
        if front_a.bit_count() <= front_b.bit_count():
            nxt = ((front_a << 1) | (front_a >> 1)
                   | (front_a << width) | (front_a >> width)) & avail_a
            if not nxt:
                return -1
            avail_a ^= nxt
            front_a = nxt
            depth_a += 1
        else:
            nxt = ((front_b << 1) | (front_b >> 1)
                   | (front_b << width) | (front_b >> width)) & avail_b
            if not nxt:
                return -1
            avail_b ^= nxt
            front_b = nxt
            depth_b += 1


def solve_array(rows, r_count, c_count, s_row, s_col, e_row, e_col):
    """Bidirectional BFS over a flat wall-padded grid. Returns steps or -1.

    Visited state lives in the grid itself: a mutable bytearray where
    side A's cells are overwritten with 1 and side B's with 2 (walls stay
    '#'), so one bytearray lookup per neighbour decides generate / skip /
    meeting. Per-side depth lists are only consulted for meeting
    candidates. Frontiers are plain lists swapped per level.
    """
    width = c_count + 2
    size = width * (r_count + 2)
    grid = bytearray(b"#" * size)
    pos = width + 1
    for row in rows:
        grid[pos:pos + c_count] = row
        pos += width
    start = (s_row + 1) * width + 1 + s_col
    goal = (e_row + 1) * width + 1 + e_col
    dist_a = [-1] * size
    dist_b = [-1] * size
    dist_a[start] = 0
    dist_b[goal] = 0
    grid[start] = 1
    grid[goal] = 2
    front_a = [start]
    front_b = [goal]
    depth_a = 0
    depth_b = 0
    wall = _WALL
    while True:
        if len(front_a) <= len(front_b):
            nd = depth_a + 1
            nxt = []
            append = nxt.append
            best = -1
            for u in front_a:
                n = u + 1
                g = grid[n]
                if g == 2:
                    cand = nd + dist_b[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 1:
                    grid[n] = 1
                    dist_a[n] = nd
                    append(n)
                n = u - 1
                g = grid[n]
                if g == 2:
                    cand = nd + dist_b[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 1:
                    grid[n] = 1
                    dist_a[n] = nd
                    append(n)
                n = u + width
                g = grid[n]
                if g == 2:
                    cand = nd + dist_b[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 1:
                    grid[n] = 1
                    dist_a[n] = nd
                    append(n)
                n = u - width
                g = grid[n]
                if g == 2:
                    cand = nd + dist_b[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 1:
                    grid[n] = 1
                    dist_a[n] = nd
                    append(n)
            if best >= 0:
                return best
            if not nxt:
                return -1
            front_a = nxt
            depth_a = nd
        else:
            nd = depth_b + 1
            nxt = []
            append = nxt.append
            best = -1
            for u in front_b:
                n = u + 1
                g = grid[n]
                if g == 1:
                    cand = nd + dist_a[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 2:
                    grid[n] = 2
                    dist_b[n] = nd
                    append(n)
                n = u - 1
                g = grid[n]
                if g == 1:
                    cand = nd + dist_a[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 2:
                    grid[n] = 2
                    dist_b[n] = nd
                    append(n)
                n = u + width
                g = grid[n]
                if g == 1:
                    cand = nd + dist_a[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 2:
                    grid[n] = 2
                    dist_b[n] = nd
                    append(n)
                n = u - width
                g = grid[n]
                if g == 1:
                    cand = nd + dist_a[n]
                    if best < 0 or cand < best:
                        best = cand
                elif g != wall and g != 2:
                    grid[n] = 2
                    dist_b[n] = nd
                    append(n)
            if best >= 0:
                return best
            if not nxt:
                return -1
            front_b = nxt
            depth_b = nd


def solve_compressed(rows, r_count, c_count, s_row, s_col, e_row, e_col,
                     junction_bits, width):
    """Corridor compression + lazy Dijkstra. Returns steps or -1.

    Cells with 3+ open neighbours (junctions) plus S and E become graph
    nodes; maximal chains of degree-2 cells between nodes collapse into
    weighted edges. Edge weights are walked on demand: Dijkstra pops a
    node, walks its corridors once, and relaxes. A pure serpentine maze
    becomes a single edge walked in one pass.
    """
    size = width * (r_count + 2)
    grid = bytearray(b"#" * size)
    pos = width + 1
    for row in rows:
        grid[pos:pos + c_count] = row
        pos += width
    grid = bytes(grid)
    wall = _WALL
    start = (s_row + 1) * width + 1 + s_col
    goal = (e_row + 1) * width + 1 + e_col
    node_id = {start: 0, goal: 1}
    node_pos = [start, goal]
    bits = junction_bits
    while bits:
        lsb = bits & -bits
        p = lsb.bit_length() - 1
        bits ^= lsb
        r, cm = divmod(p, width)
        idx = (r + 1) * width + 1 + (c_count - cm)
        if idx not in node_id:
            node_id[idx] = len(node_pos)
            node_pos.append(idx)
    mark = bytearray(size)
    for idx in node_pos:
        mark[idx] = 1
    walked = bytearray(size)  # corridor cells already traversed by a walk
    total = len(node_pos)
    dist = [-1] * total
    dist[0] = 0
    done = bytearray(total)
    adjacency = {}
    heap = [(0, 0)]
    heappop = heapq.heappop
    heappush = heapq.heappush
    while heap:
        d, u = heappop(heap)
        if done[u]:
            continue
        done[u] = 1
        if u == 1:
            return d
        edges = adjacency.get(u)
        if edges is None:
            edges = []
            adjacency[u] = edges
        u_idx = node_pos[u]
        for step in (1, -1, width, -width):
            cur = u_idx + step
            if grid[cur] == wall or walked[cur]:
                # Wall, or a corridor already walked from its other end
                # (its back-edge is already in this node's adjacency).
                continue
            steps = 1
            prev = u_idx
            travel = step
            while not mark[cur]:
                walked[cur] = 1
                m = cur + travel
                if grid[m] != wall:
                    prev = cur
                    cur = m
                    steps += 1
                    continue
                nxt = -1
                m = cur + 1
                if m != prev and grid[m] != wall:
                    nxt = m
                    travel = 1
                else:
                    m = cur - 1
                    if m != prev and grid[m] != wall:
                        nxt = m
                        travel = -1
                    else:
                        m = cur + width
                        if m != prev and grid[m] != wall:
                            nxt = m
                            travel = width
                        else:
                            m = cur - width
                            if m != prev and grid[m] != wall:
                                nxt = m
                                travel = -width
                if nxt < 0:
                    break
                prev = cur
                cur = nxt
                steps += 1
            if mark[cur]:
                v = node_id[cur]
                edges.append((v, steps))
                # Cache the reverse edge: each corridor is walked once.
                back = adjacency.get(v)
                if back is None:
                    adjacency[v] = [(u, steps)]
                else:
                    back.append((u, steps))
        for v, w in edges:
            nd = d + w
            if dist[v] < 0 or nd < dist[v]:
                dist[v] = nd
                heappush(heap, (nd, v))
    return -1


def solve_maze(rows, r_count, c_count):
    """Build the open-cell bitset, pick an engine, return the exact distance."""
    width = c_count + 2  # one wall-padding column on each side
    open_bits = 0
    shift = 1
    s_row = s_col = e_row = e_col = -1
    for r, row in enumerate(rows):
        open_bits |= int(row.translate(_BITS), 2) << shift
        shift += width
        if s_row < 0:
            c = row.find(b"S")
            if c >= 0:
                s_row, s_col = r, c
        if e_row < 0:
            c = row.find(b"E")
            if c >= 0:
                e_row, e_col = r, c
    open_cells = open_bits.bit_count()
    # Junction density separates the three regimes. Near-junction-free
    # mazes (serpentine, spiral: ratio ~0) collapse under corridor
    # compression. Corridor mazes with junctions (perfect mazes:
    # ratio ~0.05) have paths thousands of steps long, where per-cell
    # array BFS beats bigint levels. Fan-out mazes (braided ~0.18,
    # dense random ~0.38, open grids >= 0.6) are shallow and wide:
    # bit-parallel levels win by a wide margin. Thresholds sit in the
    # measured gaps (see README benchmarks).
    n1 = open_bits << 1
    n2 = open_bits >> 1
    n3 = open_bits << width
    n4 = open_bits >> width
    junction_bits = open_bits & (((n1 & n2) & (n3 | n4))
                                 | ((n3 & n4) & (n1 | n2)))
    junctions = junction_bits.bit_count()
    if junctions * 100 < open_cells * 2:
        # Almost no junctions: serpentine / spiral. Corridor compression
        # collapses the whole maze to a handful of weighted edges.
        return solve_compressed(rows, r_count, c_count, s_row, s_col,
                                e_row, e_col, junction_bits, width)
    if junctions * 100 < open_cells * 14:
        # Corridor maze with junctions (perfect mazes): flat-array
        # bidirectional BFS, whose per-cell cost beats bigint levels.
        return solve_array(rows, r_count, c_count, s_row, s_col, e_row, e_col)
    # int(row, 2) puts column 0 at the most significant bit, so the bit for
    # (r, c) is r * width + 1 + (c_count - 1 - c). The mirrored layout is
    # consistent for both endpoints, which is all BFS needs.
    s_bit = 1 << (s_row * width + 1 + (c_count - 1 - s_col))
    e_bit = 1 << (e_row * width + 1 + (c_count - 1 - e_col))
    return solve_bitset(open_bits, width, s_bit, e_bit)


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
            fh.write("\n".join(answers))
            if answers:
                fh.write("\n")


if __name__ == "__main__":
    main()
