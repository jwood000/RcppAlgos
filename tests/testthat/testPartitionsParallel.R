context("testing partitionGeneral Parallel")

test_that("padded composition workers finish a block at a nonzero offset", {
    # There are 21 * 7! + 8! = 146,160 rows. Request the last 80,001
    # so the second worker starts inside the final block of 8! rows,
    # each a permutation of 1:8 after two zeros.
    freqs <- c(3L, rep(1L, 36L))
    for (scale in list(1L, 2)) {
        v <- scale * (0:36)
        target <- scale * 36L
        rows <- compositionsGeneral(v, 10L, freqs = freqs, target = target,
                                    lower = 66160L, nThreads = 2L)
        expect_identical(
            rows,
            compositionsGeneral(v, 10L, freqs = freqs, target = target,
                                lower = 66160L, nThreads = 1L)
        )
        expect_identical(rows[80001L, ], scale * c(0L, 0L, 8:1))
    }
})

test_that("partitions/compositionsGeneral Distinct Parallel", {

    ## N.B. Parallel has no effect when number of results is less than 40000
    ## partitionsCount(20)
    ## [1] 7
    expect_identical(partitionsGeneral(20, nThreads = 2),
                     partitionsGeneral(20))

    ## Compare serial and two-thread execution
    ## partitionsCount(0:100, repetition = T)
    ## [1] 190569292
    expect_identical(partitionsGeneral(0:100, repetition = TRUE,
                                       nThreads = 1, upper = 50000),
                     partitionsGeneral(0:100, repetition = TRUE,
                                       nThreads = 2, upper = 50000))

    ###### ****************** All Results Distinct ****************** #########
    #### Distinct; Length determined internally; No zero;
    ##
    ## sum(1:41)
    ## [1] 861
    ## sum(1:42)
    ## [1] 903
    ##
    ## partitionsDesign(902)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 44583
    ##
    ## $partition_type
    ## [1] "DistinctNoZero"
    myParts = partitionsGeneral(902, nThreads = 2)
    expect_identical(myParts, partitionsGeneral(902))
    expect_identical(10000L, partitionsRank(myParts[10000, ], v = 902))

    #### Mapped version
    ##
    ## 902 * 17 + 3 * 41 = 15457
    ##
    ## partitionsDesign(3 + (1:902) * 17, 41,
    ##                  target = 15457)[c("num_partitions",
    ##                                    "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 44583
    ##
    ## $mapped_target
    ## [1] 902
    ##
    ## $partition_type
    ## [1] "DistinctNoZero"
    myParts = partitionsGeneral(3 + (1:902) * 17, 41,
                               target = 15457, nThreads = 2)
    expect_identical(myParts,
                     partitionsGeneral(3 + (1:902) * 17, 41, target = 15457))
    expect_identical(partitionsRank(myParts[10000, ],
                                    v = 3 + (1:902) * 17,
                                    target = 15457), 10000L)

    #### Distinct; Specific Length; No zero
    ##
    ## partitionsDesign(105, 10)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 62740
    ##
    ## $partition_type
    ## [1] "DistinctNoZero"
    myParts = partitionsGeneral(105, 10, nThreads = 2)
    expect_identical(myParts, partitionsGeneral(105, 10))
    expect_identical(partitionsRank(myParts[1000, ],
                                    myParts[10000, ], v = 105),
                     list(1000L, 10000L))

    #### Mapped version
    ##
    ## 105 * 3 + 6 * 10 = 375
    ##
    ## partitionsDesign(6 + (1:105) * 3, 10,
    ##                  target = 375)[c("num_partitions",
    ##                                  "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 62740
    ##
    ## $mapped_target
    ## [1] 105
    ##
    ## $partition_type
    ## [1] "DistinctNoZero"
    myParts = partitionsGeneral(6 + (1:105) * 3, 10, target = 375)
    expect_identical(partitionsGeneral(6 + (1:105) * 3, 10,
                                       target = 375, nThreads = 2),
                     myParts)
    expect_identical(partitionsRank(myParts[seq(1, 60000, 10000), ],
                                    v = 6 + (1:105) * 3, target = 375),
                     seq(1L, 60000L, 10000L))

    #### Distinct; Specific Length; One zero
    ##
    ## partitionsDesign(0:95, 10)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 62740
    ##
    ## $partition_type
    ## [1] "DistinctOneZero"
    myParts = partitionsGeneral(0:95, 10, nThreads = 2)
    expect_identical(myParts, partitionsGeneral(0:95, 10))
    expect_identical(partitionsRank(myParts[seq(1, 60000, 10000), ],
                                    v = 0:95), seq(1L, 60000L, 10000L))

    #### Mapped version. N.B. partition_type is different since we are in
    #### a mapped case.
    ##
    ## 95 * 7 = 665
    ##
    ## partitionsDesign((0:95) * 7, 10,
    ##                  target = 665)[c("num_partitions",
    ##                                  "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 62740
    ##
    ## $mapped_target
    ## [1] 105
    ##
    ## $partition_type
    ## [1] "DistinctNoZero"
    myParts = partitionsGeneral((0:95) * 7, 10, target = 665)
    expect_identical(partitionsGeneral((0:95) * 7, 10,
                                       target = 665, nThreads = 2), myParts)
    expect_identical(partitionsRank(myParts[1000, ], v = (0:95) * 7,
                                    target = 665), 1000L)

    #### Distinct; Specific Length; Multiple Zeros; Not enough to maximize
    ##
    ## partitionsDesign(0:77, 8,
    ##                  freqs = c(3, rep(1, 77)))[c("num_partitions",
    ##                                              "partition_type")]
    ## $num_partitions
    ## [1] 50349
    ##
    ## $partition_type
    ## [1] "DistinctMZ"
    myParts = partitionsGeneral(0:77, 8, freqs = c(3, rep(1, 77)))
    expect_identical(partitionsGeneral(0:77, 8, freqs = c(3, rep(1, 77)),
                                       nThreads = 2), myParts)
    expect_identical(partitionsRank(myParts[50349, ], v = 0:77,
                                    freqs = c(3, rep(1, 77))), 50349L)

    #### Mapped version
    ##
    ## 77 * 3 + 15 * 8 = 351
    ##
    ## partitionsDesign(15 + 0:70 * 3, 8, target = 351,
    ##                  freqs = c(3, rep(1, 70)))[c("num_partitions",
    ##                                              "mapped_target",
    ##                                              "partition_type")]
    ## $num_partitions
    ## [1] 50349
    ##
    ## $mapped_target
    ## [1] 77
    ##
    ## $partition_type
    ## [1] "DistinctMZ"
    myParts = partitionsGeneral(15 + 0:77 * 3, 8, target = 351,
                               freqs = c(3, rep(1, 77)), nThreads = 2)
    expect_identical(partitionsGeneral(15 + 0:77 * 3, 8, target = 351,
                                       freqs = c(3, rep(1, 77))), myParts)
    expect_identical(partitionsRank(myParts[c(1, 50349), ], v = 15 + 0:77 * 3,
                                    target = 351, freqs = c(3, rep(1, 77))),
                     c(1L, 50349L))

    #### Distinct; Specific Length; Multiple Zeros; Enough to maximize;
    #### Length is restrictive
    ##
    ## partitionsDesign(0:110, 5,
    ##                  freqs = c(8, rep(1, 110)))[c("num_partitions",
    ##                                               "partition_type")]
    ## $num_partitions
    ## [1] 47271
    ##
    ## $partition_type
    ## [1] "DistinctMZ"
    myParts = partitionsGeneral(0:110, 5, freqs = c(8, rep(1, 110)))
    expect_identical(partitionsGeneral(0:110, 5, freqs = c(8, rep(1, 110)),
                                       nThreads = 2), myParts)
    expect_identical(partitionsRank(myParts[c(1, 20000, 47271), ],
                                    v = 0:110, freqs = c(8, rep(1, 110))),
                     c(1L, 20000L, 47271L))

    #### Mapped version
    ##
    ## 110 * 2 + 19 * 5 = 315
    ##
    ## partitionsDesign(19 + (0:110) * 2, 5, target = 315,
    ##                  freqs = c(8, rep(1, 110)))[c("num_partitions",
    ##                                               "mapped_target",
    ##                                               "partition_type")]
    ## $num_partitions
    ## [1] 47271
    ##
    ## $mapped_target
    ## [1] 110
    ##
    ## $partition_type
    ## [1] "DistinctMZ"
    myParts = partitionsGeneral(19 + (0:110) * 2, 5, target = 315,
                                freqs = c(8, rep(1, 110)), nThreads = 2)
    expect_identical(partitionsGeneral(19 + (0:110) * 2, 5, target = 315,
                                       freqs = c(8, rep(1, 110))), myParts)
    expect_identical(partitionsRank(myParts[seq(15757, 47271, 15757), ],
                                    v = 19 + (0:110) * 2, target = 315,
                                    freqs = c(8, rep(1, 110))),
                     seq(15757L, 47271L, 15757L))

    #### Distinct; Length determined internally; Multiple Zeros;
    #### Enough to maximize; N.B. There is no mapped version of this case
    ##
    ## partitionsDesign(0:80,
    ##                  freqs = c(80, rep(1, 80)))[c("num_partitions",
    ##                                                 "partition_type")]
    ## $num_partitions
    ## [1] 77312
    ##
    ## $partition_type
    ## [1] "DistinctStdAll"
    myParts = partitionsGeneral(0:80, freqs = c(80, rep(1, 80)))
    expect_identical(partitionsGeneral(0:80, freqs = c(80, rep(1, 80)),
                                       nThreads = 2), myParts)
    expect_identical(partitionsRank(myParts[c(1, 12345, 77312), ],
                                    v = 0:80, freqs = c(80, rep(1, 80))),
                     c(1L, 12345L, 77312L))

    #### Distinct; Specific Length; No Zeros; Specific Target; N.B.
    #### Technically this is already a mapped case, however we will
    #### still provide an additional example
    ##
    ## partitionsDesign(40, 10, target = 115)[c("num_partitions",
    ##                                          "partition_type")]
    ## $num_partitions
    ## [1] 180436
    ##
    ## $partition_type
    ## [1] "DistCapped"
    myParts = partitionsGeneral(40, 10, target = 115, nThreads = 2)
    expect_identical(partitionsGeneral(40, 10, target = 115), myParts)
    expect_identical(partitionsRank(myParts[seq(45109, 180436, 45109), ],
                                    v = 40, target = 115),
                     seq(45109L, 180436L, 45109L))

    #### Mapped version
    ##
    ## 1001 * 10 + 115 * 107 = 22315
    ##
    #3 partitionsDesign(1001 + (1:40) * 107, 10,
    ##                  target = 22315)[c("num_partitions",
    ##                                    "mapped_target",
    ##                                    "partition_type")]
    ## $num_partitions
    ## [1] 180436
    ##
    ## $mapped_target
    ## [1] 115
    ##
    ## $partition_type
    ## [1] "DistCapped"
    myParts = partitionsGeneral(1001 + (1:40) * 107, 10,
                                target = 22315, nThreads = 2)
    expect_identical(partitionsGeneral(1001 + (1:40) * 107, 10,
                                       target = 22315), myParts)
    expect_identical(partitionsRank(a = myParts[123456, ], b = myParts[54321, ],
                                    v = 1001 + (1:40) * 107, target = 22315),
                     list(a = 123456L, b = 54321L))

    #### Distinct; Specific Length; Multi Zeros; Specific Target; N.B.
    #### Technically this is already a mapped case, however we will
    #### still provide an additional example
    ##
    ## partitionsDesign(0:30, 9, target = 115,
    ##                  freqs = c(3, rep(1, 30)))[c("num_partitions",
    ##                                              "partition_type")]
    ## $num_partitions
    ## [1] 284705
    ##
    ## $partition_type
    ## [1] "DistinctCappedMZ"
    myParts = partitionsGeneral(0:30, 9, freqs = c(3, rep(1, 30)),
                                target = 115, nThreads = 2)
    expect_identical(partitionsGeneral(0:30, 9, freqs = c(3, rep(1, 30)),
                                       target = 115), myParts)
    expect_identical(partitionsRank(myParts[seq(56941, 284705, 56941), ],
                                    v = 0:30, freqs = c(3, rep(1, 30)),
                                    target = 115), seq(56941L, 284705L, 56941L))

    #### Mapped version
    ##
    ## 1001 * 9 + 115 * 107 = 22315
    ##
    ## partitionsDesign(1001 + (0:30) * 107, 9, target = 21314,
    ##                  freqs = c(3, rep(1, 30)))[c("num_partitions",
    ##                                              "partition_type")]
    ## $num_partitions
    ## [1] 284705
    ##
    ## $partition_type
    ## [1] "DistinctCappedMZ"
    myParts = partitionsGeneral(1001 + (0:30) * 107, 9,
                                freqs = c(3, rep(1, 30)),
                                target = 21314, nThreads = 2)
    expect_identical(partitionsGeneral(1001 + (0:30) * 107, 9,
                                       freqs = c(3, rep(1, 30)),
                                       target = 21314), myParts)
    expect_identical(partitionsRank(myParts[c(1, 123456, 284705), ],
                                    v = 1001 + (0:30) * 107,
                                    freqs = c(3, rep(1, 30)),
                                    target = 21314),
                     c(1L, 123456L, 284705L))

    ###### *********************** Compositions *********************** ######
    ## compositionsDesign(40, 6)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 169200
    ##
    ## $partition_type
    ## [1] "CompDistinctNoZero"
    bench = compositionsGeneral(40, 6, nThreads = 2)
    expect_identical(compositionsGeneral(40, 6), bench)
    expect_identical(compositionsRank(bench[c(1, 84600, 169200), ],
                                      v = 40, nThreads = 2),
                     c(1L, 84600L, 169200L))

    #### Mapped version
    ##
    ## 107 * 40 + 6 * 1001 = 10286
    ##
    ## compositionsDesign(1001 + (1:40) * 107, 6, target = 10286)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 169200
    ##
    ## $partition_type
    ## [1] "CompDistinctNoZero"
    bench = compositionsGeneral(1001 + (1:40) * 107, 6,
                                target = 10286, nThreads = 2)
    expect_identical(compositionsGeneral(1001 + (1:40) * 107, 6,
                                         target = 10286), bench)
    expect_identical(compositionsRank(bench[c(1, 84600, 169200), ],
                                      v = 1001 + (1:40) * 107,
                                      target = 10286, nThreads = 2),
                     c(1L, 84600L, 169200L))

    ## compositionsDesign(20, 6, target = 40)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 160560
    ##
    ## $partition_type
    ## [1] "CompDistinctCapped"
    bench = compositionsGeneral(20, 6, target = 40, nThreads = 2)
    expect_identical(compositionsGeneral(20, 6, target = 40), bench)
    expect_identical(compositionsRank(bench[c(1L, 80280L, 160560L), ], v = 20,
                                      target = 40, nThreads = 2),
                     c(1L, 80280L, 160560L))

    #### Mapped version
    ##
    ## 107 * 40 + 6 * 1001 = 10286
    ##
    ## compositionsDesign(1001 + (1:20) * 107, 6, target = 10286)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 160560
    ##
    ## $partition_type
    ## [1] "CompDistinctCapped"
    bench = compositionsGeneral(1001 + (1:20) * 107, 6,
                                target = 10286, nThreads = 2)
    expect_identical(compositionsGeneral(1001 + (1:20) * 107, 6,
                                         target = 10286), bench)
    expect_identical(compositionsRank(bench[c(1L, 80280L, 160560L), ],
                                      v = 1001 + (1:20) * 107,
                                      target = 10286, nThreads = 2),
                     c(1L, 80280L, 160560L))

    ## compositionsDesign(0:35, 6, weak = TRUE)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 203040
    ##
    ## $mapped_target
    ## [1] 41
    ##
    ## $partition_type
    ## [1] "CompDistinctWeak"
    bench = compositionsGeneral(0:35, 6, weak = TRUE, nThreads = 2)
    expect_identical(compositionsGeneral(0:35, 6, weak = TRUE), bench)
    expect_identical(compositionsRank(bench[c(1, 67680, 135360, 203040), ],
                                      v = 0:35, nThreads = 2, weak = TRUE),
                     c(1L, 67680L, 135360L, 203040L))

    #### Mapped version
    ##
    ## 17 * 35 = 595
    ##
    ## compositionsDesign((0:35) * 17, 6, weak = TRUE)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 203040
    ##
    ## $mapped_target
    ## [1] 41
    ##
    ## $partition_type
    ## [1] "CompDistinctWeak"
    bench = compositionsGeneral((0:35) * 17, 6, weak = TRUE, nThreads = 2)
    expect_identical(compositionsGeneral((0:35) * 17, 6, weak = TRUE), bench)
    expect_identical(compositionsRank(bench[c(1L, 67680L, 135360L, 203040L), ],
                                      v = (0:35) * 17, weak = TRUE,
                                      nThreads = 2),
                     c(1L, 67680L, 135360L, 203040L))

    ## compositionsDesign(0:20, 6, weak = TRUE, target = 36)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 224640
    ##
    ## $mapped_target
    ## [1] 42
    ##
    ## $partition_type
    ## [1] "CompDistinctCapWeak"
    bench = compositionsGeneral(0:20, 6, weak = TRUE,
                                target = 36, nThreads = 2)
    expect_identical(compositionsGeneral(0:20, 6, weak = TRUE, target = 36),
                     bench)
    expect_identical(compositionsRank(bench[c(1L, 74880L, 149760L, 224640L), ],
                                      v = 0:20, weak = TRUE,
                                      target = 36, nThreads = 2),
                     c(1L, 74880L, 149760L, 224640L))

    #### Mapped version
    ##
    ## 17 * 36 = 612
    ##
    ## compositionsDesign((0:20) * 17, 6, weak = TRUE, target = 612)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 224640
    ##
    ## $mapped_target
    ## [1] 42
    ##
    ## $partition_type
    ## [1] "CompDistinctCapWeak"
    bench = compositionsGeneral((0:20) * 17, 6, weak = TRUE,
                                target = 612, nThreads = 2)
    expect_identical(compositionsGeneral((0:20) * 17, 6, weak = TRUE,
                                         target = 612), bench)
    expect_identical(compositionsRank(bench[c(1L, 74880L, 149760L, 224640L), ],
                                      v = (0:20) * 17, weak = TRUE,
                                      target = 612, nThreads = 2),
                     c(1L, 74880L, 149760L, 224640L))

    ## compositionsDesign(0:40, 6, freqs = c(4, rep(1, 40)))[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 222290
    ##
    ## $mapped_target
    ## [1] 40
    ##
    ## $partition_type
    ## [1] "CompDistinctZero"
    bench = compositionsGeneral(0:40, 6, freqs = c(4, rep(1, 40)), nThreads = 2)
    expect_identical(compositionsGeneral(0:40, 6, freqs = c(4, rep(1, 40))),
                     bench)
    expect_identical(compositionsRank(bench[c(1L, 74097L, 148194L, 222290L), ],
                                      v = 0:40, freqs = c(4, rep(1, 40)),
                                      nThreads = 2),
                     c(1L, 74097L, 148194L, 222290L))

    #### Mapped version
    ##
    ## 717 * 40 = 28680
    ##
    ## compositionsDesign((0:40) * 717, 6, freqs = c(4, rep(1, 40)))[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 222290
    ##
    ## $mapped_target
    ## [1] 40
    ##
    ## $partition_type
    ## [1] "CompDistinctZero"
    bench = compositionsGeneral((0:40) * 717, 6, freqs = c(4, rep(1, 40)),
                                nThreads = 2)
    expect_identical(compositionsGeneral((0:40) * 717, 6,
                                         freqs = c(4, rep(1, 40))), bench)
    expect_identical(compositionsRank(bench[c(1L, 74097L, 148194L, 222290L), ],
                                      v = (0:40) * 717, freqs = c(4, rep(1, 40)),
                                      nThreads = 2),
                     c(1L, 74097L, 148194L, 222290L))


    ## compositionsDesign(0:28, 7, freqs = c(4, rep(1, 28)), weak = TRUE)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 300720
    ##
    ## $mapped_target
    ## [1] 28
    ##
    ## $partition_type
    ## [1] "CompDistinctMZWeak"
    bench = compositionsGeneral(
        0:28, 7, freqs = c(4, rep(1, 28)), weak = TRUE, nThreads = 2
    )
    expect_identical(compositionsGeneral(0:28, 7, freqs = c(4, rep(1, 28)),
                                         weak = TRUE), bench)
    expect_identical(compositionsRank(bench[c(1L, 100240L, 200480L, 300720L), ],
                                      v = 0:28, freqs = c(4, rep(1, 28)),
                                      weak = TRUE, nThreads = 2),
                     c(1L, 100240L, 200480L, 300720L))

    #### Mapped version
    ##
    ## compositionsDesign((0:28) * 17, 7, freqs = c(4, rep(1, 28)), weak = TRUE)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 300720
    ##
    ## $mapped_target
    ## [1] 28
    ##
    ## $partition_type
    ## [1] "CompDistinctMZWeak"
    bench = compositionsGeneral(
        (0:28) * 17, 7, freqs = c(4, rep(1, 28)), weak = TRUE, nThreads = 2
    )
    expect_identical(compositionsGeneral((0:28) * 17, 7, freqs = c(4, rep(1, 28)),
                                         weak = TRUE), bench)
    expect_identical(compositionsRank(bench[c(1L, 100240L, 200480L, 300720L), ],
                                      v = (0:28) * 17, freqs = c(4, rep(1, 28)),
                                      weak = TRUE, nThreads = 2),
                     c(1L, 100240L, 200480L, 300720L))

    ## compositionsDesign(0:20, 6, freqs = c(4, rep(1, 20)), weak = TRUE, target = 35)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 251490
    ##
    ## $mapped_target
    ## [1] 35
    ##
    ## $partition_type
    ## [1] "CompDistinctCapMZWeak"
    bench = compositionsGeneral(
        0:20, 6, freqs = c(4, rep(1, 20)), weak = TRUE, target = 35, nThreads = 2
    )
    expect_identical(compositionsGeneral(0:20, 6, freqs = c(4, rep(1, 20)),
                                         weak = TRUE, target = 35), bench)
    expect_identical(compositionsRank(bench[c(1L, 83830L, 167660L, 251490L), ],
                                      v = 0:20, freqs = c(4, rep(1, 20)),
                                      weak = TRUE, target = 35, nThreads = 2),
                     c(1L, 83830L, 167660L, 251490L))

    ## compositionsDesign(0:20, 6, freqs = c(4, rep(1, 20)), target = 40)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 201654
    ##
    ## $mapped_target
    ## [1] 40
    ##
    ## $partition_type
    ## [1] "CompDistinctCapMZ"
    bench = compositionsGeneral(0:20, 6, freqs = c(4, rep(1, 20)),
                                target = 40, nThreads = 2)
    expect_identical(compositionsGeneral(0:20, 6, freqs = c(4, rep(1, 20)),
                                         target = 40), bench)
    expect_identical(compositionsRank(bench[c(1L, 67218L, 134436L, 201654L), ],
                                      v = 0:20, freqs = c(4, rep(1, 20)),
                                      nThreads = 2, target = 40),
                     c(1L, 67218L, 134436L, 201654L))

    #### Mapped version
    ##
    ## 717 * 40 = 28680
    ##
    ## compositionsDesign((0:20) * 717, 6, freqs = c(4, rep(1, 20)),
    ##                    target = 28680)[
    ##     c("num_partitions", "mapped_target", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 201654
    ##
    ## $mapped_target
    ## [1] 40
    ##
    ## $partition_type
    ## [1] "CompDistinctCapMZ"
    bench = compositionsGeneral((0:20) * 717, 6, freqs = c(4, rep(1, 20)),
                                target = 28680, nThreads = 2)
    expect_identical(compositionsGeneral((0:20) * 717, 6,
                                         freqs = c(4, rep(1, 20)),
                                         target = 28680), bench)
    expect_identical(compositionsRank(bench[c(1L, 67218L, 134436L, 201654L), ],
                                      v = (0:20) * 717,
                                      freqs = c(4, rep(1, 20)),
                                      nThreads = 2, target = 28680),
                     c(1L, 67218L, 134436L, 201654L))

    ##### *********** These trigger the PermutationsOnlyBranch *********** #####
    bench = compositionsGeneral(9, target = 45, nThreads = 2)
    expect_identical(compositionsGeneral(9, target = 45), bench)
    expect_identical(compositionsRank(bench[c(1L, 120960L, 241920L, 362880L), ],
                                      v = 9, nThreads = 2, target = 45),
                     c(1L, 120960L, 241920L, 362880L))
})

test_that("partitionGeneral Distinct Parallel Lower", {

    #######################################################################
    ## See commentary above
    ########********************** Lower Only *******************##########
    expect_identical(partitionsGeneral(902, lower = 17, nThreads = 2),
                     partitionsGeneral(902, lower = 17))

    expect_identical(partitionsGeneral(3 + (1:902) * 17, 41, lower = 100,
                                       target = 15457, nThreads = 2),
                     partitionsGeneral(3 + (1:902) * 17, 41, lower = 100,
                                       target = 15457))

    expect_identical(partitionsGeneral(105, 10, lower = 501, nThreads = 2),
                     partitionsGeneral(105, 10, lower = 501))

    expect_identical(partitionsGeneral(6 + (1:105) * 3, 10, lower = 13,
                                       target = 375, nThreads = 2),
                     partitionsGeneral(6 + (1:105) * 3, 10, lower = 13,
                                       target = 375))

    expect_identical(partitionsGeneral(0:95, 10, lower = 313, nThreads = 2),
                     partitionsGeneral(0:95, 10, lower = 313))

    expect_identical(partitionsGeneral((0:95) * 7, 10, lower = 123,
                                       target = 665, nThreads = 2),
                     partitionsGeneral((0:95) * 7, 10, lower = 123,
                                       target = 665))

    expect_identical(partitionsGeneral(0:77, 8, lower = 4123,
                                       freqs = c(3, rep(1, 77)),
                                       nThreads = 2),
                     partitionsGeneral(0:77, 8, lower = 4123,
                                       freqs = c(3, rep(1, 77))))

    expect_identical(partitionsGeneral(15 + 0:77 * 3, 8,
                                       lower = 321, target = 351,
                                       freqs = c(3, rep(1, 77)), nThreads = 2),
                     partitionsGeneral(15 + 0:77 * 3, 8,
                                       lower = 321, target = 351,
                                       freqs = c(3, rep(1, 77))))

    expect_identical(partitionsGeneral(0:110, 5, freqs = c(8, rep(1, 110)),
                                       lower = 5000, nThreads = 2),
                     partitionsGeneral(0:110, 5, lower = 5000,
                                       freqs = c(8, rep(1, 110))))

    expect_identical(partitionsGeneral(19 + (0:110) * 2, 5,
                                       lower = 4321, target = 315,
                                       freqs = c(8, rep(1, 110)),
                                       nThreads = 2),
                     partitionsGeneral(19 + (0:110) * 2, 5,
                                       lower = 4321, target = 315,
                                       freqs = c(8, rep(1, 110))))

    expect_identical(partitionsGeneral(0:80, freqs = c(80, rep(1, 80)),
                                       lower = 11111, nThreads = 2),
                     partitionsGeneral(0:80, lower = 11111,
                                       freqs = c(80, rep(1, 80))))

    expect_identical(partitionsGeneral(40, 10, lower = 12345,
                                       target = 115, nThreads = 2),
                     partitionsGeneral(40, 10, lower = 12345, target = 115))

    expect_identical(partitionsGeneral(1001 + (1:40) * 107, 10, lower = 12321,
                                       target = 22315, nThreads = 2),
                     partitionsGeneral(1001 + (1:40) * 107, 10, lower = 12321,
                                       target = 22315))

    expect_identical(partitionsGeneral(0:30, 9, freqs = c(3, rep(1, 30)),
                                       target = 115, lower = 2222,
                                       nThreads = 2),
                     partitionsGeneral(0:30, 9, freqs = c(3, rep(1, 30)),
                                       lower = 2222, target = 115))

    expect_identical(partitionsGeneral(1001 + (0:30) * 107, 9,
                                       freqs = c(3, rep(1, 30)),
                                       lower = 33333,
                                       target = 21314, nThreads = 2),
                     partitionsGeneral(1001 + (0:30) * 107, 9,
                                       lower = 33333,
                                       freqs = c(3, rep(1, 30)),
                                       target = 21314))
})

test_that("partition/compositionsGeneral Repetition Parallel", {

    ## N.B. Parallel has no effect when number of results is less than 40000
    ## partitionsCount(0:20, repetition = TRUE)
    ## [1] 627
    myParts = partitionsGeneral(0:20, repetition = TRUE, nThreads = 2)
    expect_identical(partitionsGeneral(0:20, repetition = TRUE), myParts)
    expect_identical(partitionsRank(myParts[c(1L, 321L, 627L), ],
                                    v = 0:20, repetition = TRUE),
                     c(1L, 321L, 627L))
    ## compositionsCount(0:10, repetition = TRUE)
    ## [1] 512
    myComps = compositionsGeneral(0:10, repetition = TRUE, nThreads = 2)
    expect_identical(compositionsGeneral(0:10, repetition = TRUE), myComps)
    expect_identical(compositionsRank(myComps[c(1L, 321L, 512L), ],
                                      v = 0:10, repetition = TRUE),
                     c(1L, 321L, 512L))

    ## Compare serial and two-thread execution
    ## partitionsCount(0:100, repetition = T)
    ## [1] 190569292
    expect_identical(partitionsGeneral(0:100, repetition = TRUE,
                                       nThreads = 1, upper = 50000),
                     partitionsGeneral(0:100, repetition = TRUE,
                                       nThreads = 2, upper = 50000))
    expect_identical(compositionsGeneral(0:30, repetition = TRUE,
                                         nThreads = 1, upper = 50000),
                     compositionsGeneral(0:30, repetition = TRUE,
                                         nThreads = 2, upper = 50000))

    ######****************** All Results Repetition **************#########
    #### Repetition; Length determined internally; Multiple Zero;
    ##
    ## partitionsDesign(0:45, repetition = TRUE)[c("num_partitions",
    ##                                             "partition_type")]
    ## $num_partitions
    ## [1] 89134
    ##
    ## $partition_type
    ## [1] "RepStdAll"
    expect_identical(partitionsGeneral(0:45, repetition = TRUE,
                                       nThreads = 2),
                     partitionsGeneral(0:45, repetition = TRUE))

    #### Mapped version
    ##
    ## 45 * 3 + 45 * 17 = 900
    ##
    ## partitionsDesign(3L + (0:45) * 17L, 46, repetition = TRUE,
    ##                  target = 900)[c("num_partitions",
    ##                                    "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 89134
    ##
    ## $mapped_target
    ## [1] 90
    ##
    ## $partition_type
    ## [1] "RepNoZero"
    myParts = partitionsGeneral(3L + (0:45) * 17L, 45,
                                repetition = TRUE,
                                target = 900L, nThreads = 2)
    expect_identical(myParts,
                     partitionsGeneral(3L + (0:45) * 17L, 45,
                                       repetition = TRUE, target = 900L))
    expect_identical(partitionsRank(myParts[c(1L, 12345L, 89134L), ],
                                    v = 3L + (0:45) * 17L, target = 900L,
                                    repetition = TRUE),
                     c(1L, 12345L, 89134L))

    #### Repetition; Length determined internally; Multiple Zero; Composition
    ##
    ## compositionsDesign(0:17, repetition = TRUE)[c("num_partitions",
    ##                                               "partition_type")]
    ## $num_partitions
    ## [1] 65536
    ##
    ## $partition_type
    ## [1] "CompRepZero"
    expect_identical(compositionsGeneral(0:17, repetition = TRUE,
                                       nThreads = 2),
                     compositionsGeneral(0:17, repetition = TRUE))

    #### Mapped version
    ##
    ## 17 * 17 = 289  // No need to supply below. See GetTarget.R
    ##
    ## compositionsDesign((0:17) * 17, repetition = TRUE)[c(
    ##       "num_partitions", "mapped_target", "partition_type"
    ## )]
    ## $num_partitions
    ## [1] 65536
    ##
    ## $mapped_target
    ## [1] 17
    ##
    ## $partition_type
    ## [1] "CompRepZero"
    expect_identical(compositionsGeneral((0:17) * 17L, repetition = TRUE,
                                         nThreads = 2),
                     compositionsGeneral((0:17) * 17L, repetition = TRUE))

    #### Repetition; Specific Length; No zero
    ##
    ## partitionsDesign(60, 10, TRUE)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 62740
    ##
    ## $partition_type
    ## [1] "RepNoZero"
    myParts = partitionsGeneral(60, 10, TRUE, nThreads = 2)
    expect_identical(partitionsGeneral(60, 10, TRUE), myParts)
    expect_identical(partitionsRank(myParts[c(1L, 12345L, 62740L), ],
                                            v = 60, repetition = TRUE),
                     c(1L, 12345L, 62740L))

    #### Mapped version
    ##
    ## 60 * 3 + 6 * 10 = 240
    ##
    ## partitionsDesign(6 + (1:60) * 3, 10, repetition = TRUE,
    ##                  target = 240)[c("num_partitions",
    ##                                  "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 62740
    ##
    ## $mapped_target
    ## [1] 60
    ##
    ## $partition_type
    ## [1] "RepNoZero"
    myParts = partitionsGeneral(6 + (1:60) * 3, 10, TRUE,
                                target = 240, nThreads = 2)
    expect_identical(partitionsGeneral(6 + (1:60) * 3, 10,
                                       TRUE, target = 240), myParts)
    expect_identical(partitionsRank(myParts[c(1L, 12345L, 62740L), ],
                                    v = 6 + (1:60) * 3,
                                    target = 240, repetition = TRUE),
                     c(1L, 12345L, 62740L))

    #### Repetition; Specific Length; No zero; Composition
    ##
    ## compositionsDesign(28, 6, TRUE)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 80730
    ##
    ## $partition_type
    ## [1] "CompRepNoZero"
    myComps = compositionsGeneral(28, 6, TRUE, nThreads = 2)
    expect_identical(compositionsGeneral(28, 6, TRUE), myComps)
    expect_identical(compositionsRank(myComps[c(1L, 12345L, 80730L), ],
                                    v = 28, repetition = TRUE),
                     c(1L, 12345L, 80730L))

    #### Mapped version
    ##
    ## 28 * 3 + 6 * 6 = 120
    ##
    ## compositionsDesign(6 + (1:28) * 3, 6, repetition = TRUE,
    ##                    target = 120)[c("num_partitions",
    ##                                    "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 80730
    ##
    ## $mapped_target
    ## [1] 28
    ##
    ## $partition_type
    ## [1] "CompRepNoZero"
    myComps = compositionsGeneral(6 + (1:28) * 3, 10, TRUE,
                                  target = 120, nThreads = 2)
    expect_identical(compositionsGeneral(6 + (1:28) * 3, 10,
                                         TRUE, target = 120), myComps)
    expect_identical(compositionsRank(myComps[c(1L, 12345L, 80730L), ],
                                      v = 6 + (1:28) * 3,
                                      target = 120, repetition = TRUE),
                     c(1L, 12345L, 80730L))

    #### Repetition; Specific Length; No zero; Composition; Specific Target
    ##
    ## compositionsDesign(15, 6, TRUE, target = 30)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 106743
    ##
    ## $partition_type
    ## [1] "CompRepCapped"
    myComps = compositionsGeneral(15, 6, TRUE, target = 30, nThreads = 2)
    expect_identical(compositionsGeneral(15, 6, TRUE, target = 30), myComps)
    expect_identical(compositionsRank(myComps[c(1L, 35581L, 71162L, 106743L), ],
                                      v = 15, repetition = TRUE, target = 30),
                     c(1L, 35581L, 71162L, 106743L))

    #### Mapped version
    ##
    ## 30 * 23 + 7 * 6 = 732
    ##
    ## compositionsDesign(7L + (1:15) * 23L, 6, TRUE, target = 732L)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 106743
    ##
    ## $partition_type
    ## [1] "CompRepCapped"
    myComps = compositionsGeneral(
        7L + (1:15) * 23L, 6, TRUE, target = 732L, nThreads = 2
    )
    expect_identical(
        compositionsGeneral(7L + (1:15) * 23L, 6, TRUE, target = 732L),
        myComps
    )
    expect_identical(compositionsRank(myComps[c(1L, 35581L, 71162L, 106743L), ],
                                      v = 7L + (1:15) * 23L, repetition = TRUE,
                                      target = 732L),
                     c(1L, 35581L, 71162L, 106743L))

    #### Repetition; Specific Length; Zero included; Composition; Specific Target
    ##
    ## compositionsDesign(0:15, 6, TRUE, target = 30)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 127821
    ##
    ## $partition_type
    ## [1] "CompRepCapZero"
    myComps = compositionsGeneral(0:15, 6, TRUE, target = 30, nThreads = 2)
    expect_identical(compositionsGeneral(0:15, 6, TRUE, target = 30), myComps)
    expect_identical(compositionsRank(myComps[c(1L, 42607L, 85214L, 127821L), ],
                                      v = 0:15, repetition = TRUE, target = 30),
                     c(1L, 42607L, 85214L, 127821L))

    #### Mapped version
    ##
    ## 30 * 23 = 690
    ##
    ## compositionsDesign((0:15) * 23, 6, TRUE, target = 690)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 127821
    ##
    ## $partition_type
    ## [1] "CompRepCapZero"
    myComps = compositionsGeneral(
        (0:15) * 23, 6, TRUE, target = 690, nThreads = 2
    )
    expect_identical(
        compositionsGeneral((0:15) * 23, 6, TRUE, target = 690), myComps
    )
    expect_identical(
        compositionsRank(myComps[c(1L, 42607L, 85214L, 127821L), ],
                         v = (0:15) * 23, repetition = TRUE, target = 690),
                     c(1L, 42607L, 85214L, 127821L)
    )

    #### Repetition; Spec Length; Zero inc; Composition; Specific Target; Weak
    ##
    ## compositionsDesign(0:12, 6, TRUE, target = 25, weak = TRUE)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 105378
    ##
    ## $partition_type
    ## [1] "CompRepWeakCap"
    myComps = compositionsGeneral(
        0:12, 6, TRUE, target = 25, weak = TRUE, nThreads = 2
    )
    expect_identical(
        compositionsGeneral(0:12, 6, TRUE, target = 25, weak = TRUE), myComps
    )
    expect_identical(compositionsRank(myComps[c(1L, 35126L, 70252L, 105378L), ],
                                      v = 0:12, repetition = TRUE,
                                      target = 25, weak = TRUE),
                     c(1L, 35126L, 70252L, 105378L))

    #### Mapped version
    ##
    ## 17 * 25 = 425
    ##
    ## compositionsDesign((0:12) * 17, 6, TRUE, target = 425, weak = TRUE)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 105378
    ##
    ## $partition_type
    ## [1] "CompRepWeakCap"
    myComps = compositionsGeneral(
        (0:12) * 17, 6, TRUE, target = 425, weak = TRUE, nThreads = 2
    )
    expect_identical(
        compositionsGeneral((0:12) * 17, 6, TRUE, target = 425, weak = TRUE),
        myComps
    )
    expect_identical(compositionsRank(myComps[c(1L, 35126L, 70252L, 105378L), ],
                                      v = (0:12) * 17, repetition = TRUE,
                                      target = 425, weak = TRUE),
                     c(1L, 35126L, 70252L, 105378L))

    #### Repetition; Specific Length; Zero included
    ##
    ## partitionsDesign(0:60, 10, TRUE)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 195491
    ##
    ## $partition_type
    ## [1] "RepShort"
    myParts = partitionsGeneral(0:60, 10, TRUE, nThreads = 2)
    expect_identical(myParts, partitionsGeneral(0:60, 10, TRUE))
    expect_identical(partitionsRank(myParts[c(1L, 123456L, 195491L), ],
                                    v = 0:60, repetition = TRUE),
                     c(1L, 123456L, 195491L))

    #### Mapped version
    ##
    ## 60 * 3 + 6 * 10 = 240
    ##
    ## partitionsDesign(6 + (0:60) * 3, 10, repetition = TRUE,
    ##                  target = 240)[c("num_partitions",
    ##                                  "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 195491
    ##
    ## $mapped_target
    ## [1] 70
    ##
    ## $partition_type
    ## [1] "RepNoZero"
    myParts = partitionsGeneral(6 + (0:60) * 3, 10, TRUE,
                                target = 240, nThreads = 2)
    expect_identical(partitionsGeneral(6 + (0:60) * 3, 10,
                                       TRUE, target = 240), myParts)
    expect_identical(partitionsRank(myParts[c(1L, 123456L, 195491L), ],
                                    v = 6 + (0:60) * 3,
                                    target = 240, repetition = TRUE),
                     c(1L, 123456L, 195491L))

    #### Repetition; Specific Length; Zero included; Composition
    ##
    ## compositionsDesign(0:28, 6, TRUE)[c("num_partitions", "partition_type")]
    ## $num_partitions
    ## [1] 101584
    ##
    ## $partition_type
    ## [1] "CompRepZero"
    myComps = compositionsGeneral(0:28, 6, TRUE, nThreads = 2)
    expect_identical(myComps, compositionsGeneral(0:28, 6, TRUE))
    expect_identical(compositionsRank(myComps[c(1L, 12345L, 101584L), ],
                                      v = 0:28, repetition = TRUE),
                     c(1L, 12345L, 101584L))

    #### Mapped version
    ##
    ## 28 * 3 = 84  // No need to supply below. See GetTarget.R
    ##
    ## compositionsDesign((0:28) * 3, 6, repetition = TRUE,
    ##                    target = 84)[c("num_partitions",
    ##                                   "mapped_target", "partition_type")]
    ## $num_partitions
    ## [1] 101584
    ##
    ## $mapped_target
    ## [1] 28
    ##
    ## $partition_type
    ## [1] "CompRepZero"
    myComps = compositionsGeneral((0:28) * 3, 6, TRUE, nThreads = 2)
    expect_identical(myComps, compositionsGeneral((0:28) * 3, 6, TRUE))
    expect_identical(compositionsRank(myComps[c(1L, 12345L, 101584L), ],
                                      v = (0:28) * 3, repetition = TRUE),
                     c(1L, 12345L, 101584L))

    #### Repetition; Specific Length; No Zeros; Specific Target; N.B.
    #### Technically this is already a mapped case, however we will
    #### still provide an additional example
    ##
    ## partitionsDesign(18, 10, TRUE, target = 100)[c("num_partitions",
    ##                                                "partition_type")]
    ## $num_partitions
    ## [1] 161073
    ##
    ## $partition_type
    ## [1] "RepCapped"
    myParts = partitionsGeneral(18, 10, TRUE,
                                target = 100, nThreads = 2)
    expect_identical(myParts, partitionsGeneral(18, 10, TRUE, target = 100))
    expect_identical(partitionsRank(myParts[c(1, 10000, 161073), ],
                                    v = 18, target = 100,
                                    repetition = TRUE),
                     c(1L, 10000L, 161073L))

    #### Mapped version
    ##
    ## 1001 * 10 + 100 * 107 = 20710
    ##
    ## partitionsDesign(1001 + (1:18) * 107, 10, TRUE,
    ##                  target = 20710)[c("num_partitions",
    ##                                    "mapped_target",
    ##                                    "partition_type")]
    ## $num_partitions
    ## [1] 161073
    ##
    ## $mapped_target
    ## [1] 100
    ##
    ## $partition_type
    ## [1] "RepCapped"
    myParts = partitionsGeneral(1001 + (1:18) * 107, 10, TRUE,
                                target = 20710, nThreads = 2)
    expect_identical(partitionsGeneral(1001 + (1:18) * 107, 10, TRUE,
                                       target = 20710), myParts)
    expect_identical(partitionsRank(myParts[c(1, 10000, 161073), ],
                                    v = 1001 + (1:18) * 107,
                                    target = 20710, repetition = TRUE),
                     c(1L, 10000L, 161073L))

    #### Repetition; Specific Length; Zero included; Weak Composition
    ##
    ## compositionsDesign(0:10, repetition = TRUE, weak = TRUE)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 92378
    ##
    ## $partition_type
    ## [1] "CompRepWeak"
    myComps = compositionsGeneral(
        0:10, repetition = TRUE, weak = TRUE, nThreads = 2
    )
    expect_identical(
        myComps, compositionsGeneral(0:10, repetition = TRUE, weak = TRUE)
    )
    expect_identical(compositionsRank(myComps[c(1L, 12345L, 92378L), ],
                                      v = 0:10, repetition = TRUE, weak = TRUE),
                     c(1L, 12345L, 92378L))

    #### Mapped version
    ##
    ## 10 * 3 = 30  // No need to supply below. See GetTarget.R
    ##
    ## compositionsDesign((0:10) * 3, repetition = TRUE, weak = TRUE)[
    ##     c("num_partitions", "partition_type")
    ## ]
    ## $num_partitions
    ## [1] 92378
    ##
    ## $partition_type
    ## [1] "CompRepNoZero"
    myComps = compositionsGeneral(
        (0:10) * 3, repetition = TRUE, weak = TRUE, nThreads = 2
    )
    expect_identical(
        myComps, compositionsGeneral((0:10) * 3, repetition = TRUE, weak = TRUE)
    )
    expect_identical(compositionsRank(myComps[c(1L, 12345L, 92378L), ],
                                      v = (0:10) * 3, repetition = TRUE,
                                      weak = TRUE),
                     c(1L, 12345L, 92378L))


    a <- compositionsGeneral(0:10, repetition = TRUE, weak = TRUE, nThreads = 2)
})

test_that("partitionGeneral Repetition Parallel Lower", {

    #######################################################################
    ## See commentary above
    ########********************** Lower Only *******************##########
    expect_identical(partitionsGeneral(0:45, repetition = TRUE,
                                       nThreads = 2, lower = 101),
                     partitionsGeneral(0:45, repetition = TRUE,
                                       lower = 101))

    expect_identical(partitionsGeneral(3L + (0:45) * 17L, 46,
                                       repetition = TRUE, lower = 3333,
                                       target = 903L, nThreads = 2),
                     partitionsGeneral(3L + (0:45) * 17L, 46, lower = 3333,
                                       repetition = TRUE, target = 903L))

    expect_identical(partitionsGeneral(60, 10, TRUE,
                                       nThreads = 2, lower = 22741),
                     partitionsGeneral(60, 10, TRUE, lower = 22741))

    expect_identical(partitionsGeneral(6 + (1:60) * 3, 10, TRUE,
                                       target = 240, lower = 12321,
                                       nThreads = 2),
                     partitionsGeneral(6 + (1:60) * 3, 10,
                                       TRUE, target = 240, lower = 12321))

    expect_identical(partitionsGeneral(0:60, 10, TRUE,
                                       lower = 43212, nThreads = 2),
                     partitionsGeneral(0:60, 10, TRUE, lower = 43212))

    expect_identical(partitionsGeneral(6 + (0:60) * 3, 10, TRUE,
                                       target = 240, nThreads = 2,
                                       lower = 54321),
                     partitionsGeneral(6 + (0:60) * 3, 10,
                                       TRUE, target = 240,
                                       lower = 54321))

    expect_identical(partitionsGeneral(18, 10, TRUE, lower = 2,
                                       target = 100, nThreads = 2),
                     partitionsGeneral(18, 10, TRUE, lower = 2,
                                       target = 100))

    expect_identical(partitionsGeneral(1001 + (1:18) * 107, 10, TRUE,
                                       target = 20710, lower = 2121,
                                       nThreads = 2),
                     partitionsGeneral(1001 + (1:18) * 107, 10, TRUE,
                                       target = 20710, lower = 2121))
})


test_that("Bounded multiset generation agrees across APIs and threads", {
    # Exceed the 40,000-row threshold and split into unequal worker ranges.
    size <- 40001L
    for (case in list(list(cap = 40L, width = 10L, target = 100L,
                          freqs = rep(5:1, each = 8)),
                      list(cap = 100L, width = 20L, target = 500L,
                           freqs = rep(2:4, length.out = 100)))) {
        v <- seq_len(case$cap)
        total <- partitionsCount(v, case$width, freqs = case$freqs,
                                 target = case$target)
        expect_identical(inherits(total, "bigz"), case$cap == 100L)
        lower <- if (inherits(total, "bigz")) total - size + 1L else 17L
        upper <- lower + size - 1L
        bench <- partitionsGeneral(v, case$width, freqs = case$freqs,
                                   target = case$target, lower = lower,
                                   upper = upper, nThreads = 1)
        expect_identical(nrow(bench), size)
        selected <- c(1L, size %/% 2L, size %/% 2L + 1L, size)
        expect_identical(
            partitionsSample(v, case$width, freqs = case$freqs,
                             target = case$target,
                             sampleVec = lower + selected - 1L),
            bench[selected, , drop = FALSE]
        )
        for (mapping in list(c(1L, 0L), c(1L, -1L), c(2e9, 7))) {
            mapped <- v * mapping[1L] + mapping[2L]
            target <- case$target * mapping[1L] + case$width * mapping[2L]
            expected <- bench * mapping[1L] + mapping[2L]
            expect_identical(
                partitionsGeneral(mapped, case$width, freqs = case$freqs,
                                  target = target, lower = lower,
                                  upper = upper, nThreads = 2),
                expected
            )
            expect_identical(
                comboGeneral(mapped, case$width, freqs = case$freqs,
                             constraintFun = "sum", comparisonFun = "==",
                             limitConstraints = target, lower = lower,
                             upper = upper, nThreads = 2, keepResults = FALSE),
                expected
            )
            expect_identical(
                comboGeneral(mapped, case$width, freqs = case$freqs,
                             constraintFun = "sum", comparisonFun = "==",
                             limitConstraints = target, lower = lower,
                             upper = upper, nThreads = 2, keepResults = TRUE),
                unname(cbind(expected, rep(target, size)))
            )
        }
    }
})
