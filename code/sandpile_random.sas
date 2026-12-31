proc iml;
   /* Grid initialization */
   n = 50;
   nGrains = 100000;
   grid = j(n, n, 0);
   avalancheSize = j(0,1,.);
   avalancheDuration = j(0,1,.);

   /* Grain deposition loop */
   do i = 1 to nGrains;
      /* Random coordinates */
      x = floor(n*randfun(1,"Uniform")) + 1;
      y = floor(n*randfun(1,"Uniform")) + 1;

      grid[x,y] = grid[x,y] + 1;

      /* Initialize avalanche size and duration */
      size = 0;
      duration = 0;

      do while (max(grid) >= 4);
         unstableSites = loc(grid >= 4);
         size = size + ncol(unstableSites);
         duration = duration + 1;

         grid[unstableSites] = grid[unstableSites] - 4;

         /* Neighbouring positions */
         left = unstableSites - 1;
         right = unstableSites + 1;
         up = unstableSites - n;
         down = unstableSites + n;

         /* Redistribute grains to existing neighbours */
         id = loc(mod(unstableSites-1, n) > 0);
         if ncol(id) > 0 then grid[left[id]] = grid[left[id]] + 1;
         id = loc(mod(unstableSites, n) > 0);
         if ncol(id) > 0 then grid[right[id]] = grid[right[id]] + 1;
         id = loc(unstableSites > n);
         if ncol(id) > 0 then grid[up[id]] = grid[up[id]] + 1;
         id = loc(unstableSites <= n*n-n);
         if ncol(id) > 0 then grid[down[id]] = grid[down[id]] + 1;
      end;

      /*Record avalanche sizes & durations after the transient period*/
      if size > 0 & i > 20000 then do;
         avalancheSize = avalancheSize // size;
         avalancheDuration = avalancheDuration // duration;
      end;
   end;

   avalancheData = avalancheSize || avalancheDuration;
   /*Create the avalanche dataset*/
   create avalanches
      from avalancheData
      [colname={"avalanche_size" "avalanche_duration"}];
   append from avalancheData;
   close avalanches;

   /*Sandpile heat map*/
   call heatmapcont(grid)
      colorramp={'CXF2E9F7' 'CXDCC6E8' 'CXB08AC6' 'CX8064A2'}
      displayoutlines=0;
quit;
\end{lstlisting}

\begin{lstlisting}
/*Create the avalanche-size frequency table*/
proc freq data=avalanches noprint;
   table avalanche_size / out=size_frequency;
run;

/*Add frequency percentages and logarithms*/
data size_frequency;
   set size_frequency;
   probability = percent / 100;
   log_size = log(avalanche_size);
   log_probability = log(probability);
run;

/*Add the average response to the avalanche dataset*/
data avalanches;
   set avalanches;
   average_response = avalanche_size / avalanche_duration;
   observation = _N_;
run;

/*Weighted duration distribution*/
proc means data=avalanches noprint nway;
   class avalanche_duration;
   var average_response;
   output out=duration_frequency(drop=_type_ _freq_)
          sum=total_weight;
run;

/*Add logarithms to the duration frequency table*/
data duration_frequency;
   set duration_frequency;
   log_duration = log(avalanche_duration);
   log_weight = log(total_weight);
run;

/*Histogram of avalanche-size frequencies*/
proc sgplot data=avalanches;
    histogram avalanche_size / nbins=100 scale=count
        transparency=0.2 fillattrs=(color=CX8064A2);
    density avalanche_size / type=kernel
        lineattrs=(color=black thickness=1);
    xaxis label="Avalanche size";
    yaxis label="Frequency";
    title "Avalanche-size frequency distribution";
run;
\end{lstlisting}

\begin{lstlisting}
proc iml;
   /* Define the Theil-Sen estimator */
   start TheilSen(X,Y);
      XY = X||Y;
      combinations = allcomb(nrow(XY),2);
      point1 = XY[combinations[,1],];
      point2 = XY[combinations[,2],];
      slopes = (point1[,2]-point2[,2])/
               (point1[,1]-point2[,1]);
      slope = median(slopes);
      intercept = median(XY[,2]-slope*XY[,1]);
      return(slope||intercept);
   finish TheilSen;

   /*Store log-transformed avalanche sizes and frequencies*/
   use size_frequency where(count >= 10);
   read all var {log_size log_probability} into size_data;
   close size_frequency;

   size_results = TheilSen(size_data[,1], size_data[,2]);
   tau = -size_results[1];
   print size_results[colname={"Slope" "Intercept"}];

   /*Store log-transformed durations and weighted frequencies*/
   use duration_frequency
      where(avalanche_duration >= 2 & avalanche_duration <= 90);
   read all var {log_duration log_weight} into duration_data;
   close duration_frequency;

   duration_results = TheilSen(duration_data[,1], duration_data[,2]);
   alpha = -duration_results[1];
   beta = 2 - alpha;
   intercept_duration = duration_results[2];
   print intercept_duration alpha beta;

   /*Store regression coefficients*/
   call symputx("size_slope", size_results[1]);
   call symputx("size_intercept", size_results[2]);
   call symputx("duration_slope", duration_results[1]);
   call symputx("duration_intercept", duration_results[2]);

quit;

/*Log-log plots of avalanche sizes and durations*/

proc sgplot data=size_frequency;
   scatter x=log_size y=log_probability /
      markerattrs=(symbol=circle color=black size=6);
   lineparm x=0 y=&size_intercept slope=&size_slope /
      lineattrs=(color=purple thickness=2)
      legendlabel="Theil-Sen regression";
   xaxis label="Log(avalanche size)";
   yaxis label="Log(frequency)";
   keylegend / location=inside position=bottomleft across=1;
   title "Avalanche-size distribution (log-log scale)";
run;

proc sgplot data=duration_frequency;
   where avalanche_duration >= 2 & avalanche_duration <= 90;
   scatter x=log_duration y=log_weight /
      markerattrs=(symbol=circle color=black size=5);
   lineparm x=0 y=&duration_intercept slope=&duration_slope /
      lineattrs=(color=purple thickness=2)
      legendlabel="Theil-Sen regression";
   xaxis label="Log(avalanche duration)";
   yaxis label="Log(weighted frequency)";
   title "Avalanche-duration distribution weighted by s/t (log-log scale)";
run;