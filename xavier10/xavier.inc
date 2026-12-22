// SPDX-FileCopyrightText: Copyright (c) NumeriCor GmbH
// SPDX-License-Identifier: Apache-2.0

      SCOTCH_Dgraph dual, quotient;
      SCOTCH_Dmesh  dmesh;

      SCOTCH_dgraphInit (&dual,     comm);
      SCOTCH_dgraphInit (&quotient, comm);
      SCOTCH_dmeshInit  (&dmesh,    comm);
      hashmap::unordered_map<mesh_int_t, mesh_int_t> continuous_tags;
      int tags_count = 0;
      for (int i = 0; i < unique_tags.size(); i++) {
        int tag = unique_tags[i];
        int cellnumber = ((tag - 100 - (tag & 1)) / 2); // use .intra / .extra ?

        int index = continuous_tags.at(cellnumber, -1);
        if (index == -1) {
          continuous_tags[cellnumber] = tags_count;
          tags_count += 1;
        }
      }

      auto& eelmloctab = mesh.con;
      t1 = MPI_Wtime();
      if (SCOTCH_dmeshBuildAdm (
        &dmesh,
        0, // baseval
        mesh.l_numelem, // velmlocnbr
        (SCOTCH_Num*) mesh.dsp.data(), // velmloctab
        4 * mesh.l_numelem, // eelmlocnbr (4 * velmlocnbr)
        eelmloctab.data(),  // (edgearray)
        mesh.g_numelem      // glbelmnbr
      ) != 0)  { log_msg(0,5,0, "\nerror: fail to build SCOTCH_dmesh"); EXIT(1); }
      t2 = MPI_Wtime();
      if(verb==10) log_msg(NULL, 0, 0, "Mesh done in %f sec.", float(t2 - t1));

      t1 = MPI_Wtime();
      if (SCOTCH_dmeshDgraphDual(&dmesh, &dual, 3) != 0) { log_msg(0,5,0, "\nerror: fail to build SCOTCH_dmesh"); EXIT(1); }
      // if (SCOTCH_dgraphCheck(&dual) != 0)                { log_msg(0,5,0, "\nerror: check dual"); EXIT(1); }
      if (SCOTCH_dgraphGhst (&dual) != 0)                { log_msg(0,5,0, "\nerror: ghst"); EXIT(1); }

      SCOTCH_Num vertlocnbr, vertgstnbr;
      SCOTCH_dgraphData (&dual, NULL, NULL, &vertlocnbr, NULL, &vertgstnbr, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
      t2 = MPI_Wtime();
      if(verb==10) log_msg(NULL, 0, 0, "Dual done in %f sec.", float(t2 - t1));

      SF::vector<SCOTCH_Num> partloctab (vertgstnbr);
      for(int i = 0; i < mesh.l_numelem; i++) {
        int t = tag[i];
        int cellnumber = ((t - 100 - (t & 1)) /2);
        partloctab[i] = continuous_tags.at(cellnumber, -1);
      }

      if (SCOTCH_dgraphQuotient (&dual, tags_count, partloctab.data(), &quotient) != 0) { log_msg(0,5,0, "\nerror: quotient build"); EXIT(1); }
      // if (SCOTCH_dgraphCheck(&quotient) != 0)           { log_msg(0,5,0, "\nerror: check quotient"); EXIT(1); }

      SCOTCH_Num quotlocnbr;
      SCOTCH_dgraphSize(&quotient, NULL, &quotlocnbr, NULL, NULL);

      SCOTCH_Strat      strat;
      SCOTCH_stratInit(&strat);

      double tol = 0.005;
      SCOTCH_Num stratval = 0;
      stratval |= SCOTCH_STRATQUALITY;

      SF::vector<SCOTCH_Num> quotpartloctab(quotlocnbr);
      SF::vector<mesh_int_t> quotpartglbtab(tags_count, -1);

      SCOTCH_Num npart = size;
      if (SCOTCH_stratDgraphMapBuild (&strat, stratval, size, npart, tol) != 0)     { log_msg(0,5,0, "error: scotch strat build\n"); EXIT(1); }
      if (SCOTCH_dgraphPart (&quotient, npart, &strat, quotpartloctab.data()) != 0) { log_msg(0,5,0, "error: partitioning\n"); EXIT(1); }

      make_global(quotpartloctab, quotpartglbtab, comm);

      for(SCOTCH_Num i = 0; i < part.size(); i++) {
        part[i] = quotpartglbtab[partloctab[i]];
      }

      SCOTCH_dmeshExit(&dmesh);
      SCOTCH_dgraphExit(&quotient);
      SCOTCH_dgraphExit(&dual);
      SCOTCH_stratExit(&strat);
