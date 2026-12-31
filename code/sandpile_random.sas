proc iml;
   /* Grid initialisation */
   n = 50;
   ngrains = 100000;
   grille = j(n, n, 0);
   taille_avalanche = j(0,1,.);
   duree_avalanche  = j(0,1,.);

   /* Grain deposition loop */
   do i = 1 to ngrains;
      /* Random coordinates */
      x = floor(n*randfun(1,"Uniform")) + 1;
      y = floor(n*randfun(1,"Uniform")) + 1;

      grille[x,y] = grille[x,y] + 1;
      /* Initialise avalanche size and duration */
      taille = 0;
      temps  = 0;

      do while (max(grille) >= 4);
         surcharge = loc(grille >= 4);
         taille = taille + ncol(surcharge);
         temps  = temps + 1;

         grille[surcharge] = grille[surcharge] - 4;

         /* Neighbouring positions */
         g = surcharge - 1;
         d = surcharge + 1;
         h = surcharge - n;
         b = surcharge + n;

         /* Redistribute grains to existing neighbours */
         id = loc(mod(surcharge-1, n) > 0);
         if ncol(id) > 0 then grille[g[id]] = grille[g[id]] + 1;
         id = loc(mod(surcharge, n) > 0);
         if ncol(id) > 0 then grille[d[id]] = grille[d[id]] + 1;
         id = loc(surcharge > n);
         if ncol(id) > 0 then grille[h[id]] = grille[h[id]] + 1;
         id = loc(surcharge <= n*n-n);
         if ncol(id) > 0 then grille[b[id]] = grille[b[id]] + 1;
      end;

      /* Record avalanche sizes and durations after the transient period */
      if taille > 0 & i > 20000 then do;
         taille_avalanche = taille_avalanche // taille;
         duree_avalanche  = duree_avalanche // temps;
      end;
   end;

   avalanches = taille_avalanche || duree_avalanche;

   /* Create the avalanche dataset */
   create avalanches
      from avalanches
      [colname={"taille_avalanche" "duree_avalanche"}];
   append from avalanches;
   close avalanches;

   /* Sandpile heat map */
   call heatmapcont(grille)
      colorramp={'CXF2E9F7' 'CXDCC6E8' 'CXB08AC6' 'CX8064A2'}
      displayoutlines=0;
quit;
/* Create the avalanche-size frequency table */
proc freq data=avalanches noprint;
   table taille_avalanche / out=frequence_taille_avalanches;
run;

/* Add frequency percentages and logarithms */
data frequence_taille_avalanches;
   set frequence_taille_avalanches;
   p = percent / 100;
   log_taille = log(taille_avalanche);
   log_p = log(p);
run;

/* Add the average response to the avalanche dataset */
data avalanches;
   set avalanches;
   poids = taille_avalanche / duree_avalanche;
   observations = _N_;
run;

/* Weighted duration distribution */
proc means data=avalanches noprint nway;
   class duree_avalanche;
   var poids;
   output out=frequence_duree_avalanches(drop=_type_ _freq_) sum=poids_total;
run;

/* Add logarithms to the duration frequency table */
data frequence_duree_avalanches;
   set frequence_duree_avalanches;
   log_duree = log(duree_avalanche);
   log_poids = log(poids_total);
run;

/* Histogram of avalanche-size frequencies */
proc sgplot data=avalanches;
    histogram taille_avalanche / nbins=100 scale=count transparency=0.2 fillattrs=(color=CX8064A2);
    density taille_avalanche/ type=kernel lineattrs=(color=black thickness=1);
    xaxis label="Avalanche size";
    yaxis label="Frequency";
    title "Avalanche-size frequency distribution";
run;
/* Theil-Sen regression */
proc iml ;

   /* Define the Theil-Sen estimator */
   start Theil(X,Y);
      XY = X||Y;
      comb = allcomb(nrow(XY),2) ;
      t1 = XY[comb[,1],];
      t2 = XY[comb[,2],];
      slope = (t1[,2]-t2[,2])/(t1[,1]-t2[,1]);
      m = median(slope);
      b = median(XY[,2]-m*XY[,1]);
      return(m||b);
   finish Theil;

   /* Store log-transformed avalanche sizes and frequencies */
   use frequence_taille_avalanches where(count >= 10);
   read all var {log_taille log_p} into donnees_t;
   close frequence_taille_avalanches;
   resultat_t = Theil(donnees_t[,1], donnees_t[,2]);
   tau = -resultat_t[1];
   print resultat_t[colname ={"Slope" "Intercept"}] ;

   /* Store log-transformed durations and weighted frequencies */
   use frequence_duree_avalanches
      where(duree_avalanche >= 2 & duree_avalanche <= 90);
   read all var {log_duree log_poids} into donnees_d;
   close frequence_duree_avalanches;
   resultat_d = Theil(donnees_d[,1], donnees_d[,2]);
   alpha = -resultat_d[1];
   B = 2 - alpha;
   c = resultat_d[,2] ;
   print c alpha B;

   /* Store regression coefficients */
   call symputx("a_taille", resultat_t[1]);
   call symputx("b_taille", resultat_t[2]);
   call symputx("a_duree",  resultat_d[1]);
   call symputx("b_duree",  resultat_d[2]);
quit;

/* Log-log plots of avalanche sizes and durations */
proc sgplot data=frequence_taille_avalanches;
   scatter x=log_taille y=log_p / markerattrs=(symbol=circle color=black size=6);
   lineparm x=0 y=&b_taille slope=&a_taille / lineattrs=(color=purple thickness=2) legendlabel="Theil-Sen regression";
   xaxis label="Log(avalanche size)";
   yaxis label="Log(frequency)";
   keylegend / location=inside position=bottomleft across=1;
   title "Avalanche-size distribution (log-log scale)";
run;

proc sgplot data=frequence_duree_avalanches;
   where(duree_avalanche >= 2 & duree_avalanche <= 90);
   scatter x=log_duree y=log_poids / markerattrs=(symbol=circle color=black size=5);
   lineparm x=0 y=&b_duree slope=&a_duree / lineattrs=(color=purple thickness=2) legendlabel="Theil-Sen regression";
   xaxis label="Log(avalanche duration)";
   yaxis label="Log(weighted frequency)";
   title "Avalanche-duration distribution weighted by s/t (log-log scale)";
run;