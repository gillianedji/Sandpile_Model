proc iml;

    /* Initialize the grid */
    n = 201;
    grid = j(n, n, 0);
    center = ceil(n / 2);
    grid[center, center] = 1000000;

    /* Continue until all sites are stable */
    do while (max(grid) >= 4);

        /* Identify unstable sites */
        unstable = loc(grid >= 4);

        /* Remove four grains from each unstable site */
        grid[unstable] = grid[unstable] - 4;

        /* Neighbor indices */
        left  = unstable - 1;
        right = unstable + 1;
        up    = unstable - n;
        down  = unstable + n;

        /* Redistribute grains to valid neighboring sites */

        idx = loc(mod(unstable - 1, n) > 0);
        if ncol(idx) > 0 then
            grid[left[idx]] = grid[left[idx]] + 1;

        idx = loc(mod(unstable, n) > 0);
        if ncol(idx) > 0 then
            grid[right[idx]] = grid[right[idx]] + 1;

        idx = loc(unstable > n);
        if ncol(idx) > 0 then
            grid[up[idx]] = grid[up[idx]] + 1;

        idx = loc(unstable <= n*n - n);
        if ncol(idx) > 0 then
            grid[down[idx]] = grid[down[idx]] + 1;

    end;

    /* Display the final stable configuration */
    call heatmapcont(grid)
        colorramp={
            'CXF2E9F7'
            'CXDCC6E8'
            'CXB08AC6'
            'CX8064A2'
        }
        displayoutlines=0;

    /* Measure reflection symmetry */

    grid_transpose = grid`;

    diagonal1 = (grid = grid_transpose)[:];

    diagonal2 = (
        grid = grid_transpose[n:1, n:1]
    )[:];

    horizontal = (
        grid = grid[n:1, ]
    )[:];

    vertical = (
        grid = grid[ ,n:1]
    )[:];

    print diagonal1 diagonal2 horizontal vertical;

quit;