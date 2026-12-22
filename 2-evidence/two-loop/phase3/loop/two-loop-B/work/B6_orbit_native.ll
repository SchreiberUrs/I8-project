target triple = "x86_64-pc-windows-msvc"
define dllexport void @write_words(i64 %n, i64 %limbs, ptr %raw, ptr %z, ptr %abi) {
entry:
  br label %v1
v1:
  %v4 = phi i64 [ 0, %entry ], [ %v9, %v2 ]
  %v5 = icmp ult i64 %v4, %n
  br i1 %v5, label %v2, label %v3
v2:
  %v6 = mul i64 %v4, %limbs
  %v7 = getelementptr i64, ptr %raw, i64 %v6
  %v8 = getelementptr i64, ptr %z, i64 %v4
  call void %abi(ptr %v8, ptr %v7, i64 %limbs)
  %v9 = add i64 %v4, 1
  br label %v1
v3:
  ret void
}

define dllexport void @read_words(i64 %n, i64 %limbs, ptr %raw, ptr %z, ptr %abi) {
entry:
  br label %v1
v1:
  %v4 = phi i64 [ 0, %entry ], [ %v9, %v2 ]
  %v5 = icmp ult i64 %v4, %n
  br i1 %v5, label %v2, label %v3
v2:
  %v6 = mul i64 %v4, %limbs
  %v7 = getelementptr i64, ptr %raw, i64 %v6
  %v8 = getelementptr i64, ptr %z, i64 %v4
  call void %abi(ptr %v7, i64 %limbs, ptr %v8)
  %v9 = add i64 %v4, 1
  br label %v1
v3:
  ret void
}

define dllexport void @atom1(i64 %n, ptr %xx, ptr %yy, ptr %zz, ptr %ix, ptr %iy, ptr %iz, ptr %add, ptr %sub) {
entry:
  br label %v1
v1:
  %v4 = phi i64 [ 0, %entry ], [ %v160, %v159 ]
  %v5 = icmp ult i64 %v4, %n
  br i1 %v5, label %v2, label %v3
v2:
  %v6 = getelementptr i64, ptr %ix, i64 %v4
  %v7 = load i64, ptr %v6, align 8
  %v8 = mul i64 %v7, 6
  %v9 = getelementptr i64, ptr %xx, i64 %v8
  %v10 = getelementptr i64, ptr %iy, i64 %v4
  %v11 = load i64, ptr %v10, align 8
  %v12 = mul i64 %v11, 6
  %v13 = getelementptr i64, ptr %yy, i64 %v12
  %v14 = getelementptr i64, ptr %iz, i64 %v4
  %v15 = load i64, ptr %v14, align 8
  %v16 = mul i64 %v15, 10
  %v17 = getelementptr i64, ptr %zz, i64 %v16
  %v18 = getelementptr i64, ptr %v9, i64 0
  %v19 = getelementptr i64, ptr %v9, i64 1
  %v20 = getelementptr i64, ptr %v9, i64 2
  %v21 = getelementptr i64, ptr %v9, i64 3
  %v22 = getelementptr i64, ptr %v9, i64 4
  %v23 = getelementptr i64, ptr %v9, i64 5
  %v24 = getelementptr i64, ptr %v13, i64 0
  %v25 = getelementptr i64, ptr %v13, i64 1
  %v26 = getelementptr i64, ptr %v13, i64 2
  %v27 = getelementptr i64, ptr %v13, i64 3
  %v28 = getelementptr i64, ptr %v13, i64 4
  %v29 = getelementptr i64, ptr %v13, i64 5
  %v30 = getelementptr i64, ptr %v17, i64 0
  %v31 = getelementptr i64, ptr %v17, i64 1
  %v32 = getelementptr i64, ptr %v17, i64 2
  %v33 = getelementptr i64, ptr %v17, i64 3
  %v34 = getelementptr i64, ptr %v17, i64 4
  %v35 = getelementptr i64, ptr %v17, i64 5
  %v36 = getelementptr i64, ptr %v17, i64 6
  %v37 = getelementptr i64, ptr %v17, i64 7
  %v38 = getelementptr i64, ptr %v17, i64 8
  %v39 = getelementptr i64, ptr %v17, i64 9
  %v40 = load i64, ptr %v18, align 8
  %v41 = icmp ne i64 %v40, 0
  %v42 = load i64, ptr %v19, align 8
  %v43 = icmp ne i64 %v42, 0
  %v44 = load i64, ptr %v20, align 8
  %v45 = icmp ne i64 %v44, 0
  %v46 = load i64, ptr %v21, align 8
  %v47 = icmp ne i64 %v46, 0
  %v48 = load i64, ptr %v22, align 8
  %v49 = icmp ne i64 %v48, 0
  %v50 = load i64, ptr %v23, align 8
  %v51 = icmp ne i64 %v50, 0
  %v52 = load i64, ptr %v24, align 8
  %v53 = icmp ne i64 %v52, 0
  %v54 = load i64, ptr %v25, align 8
  %v55 = icmp ne i64 %v54, 0
  %v56 = load i64, ptr %v26, align 8
  %v57 = icmp ne i64 %v56, 0
  %v58 = load i64, ptr %v27, align 8
  %v59 = icmp ne i64 %v58, 0
  %v60 = load i64, ptr %v28, align 8
  %v61 = icmp ne i64 %v60, 0
  %v62 = load i64, ptr %v29, align 8
  %v63 = icmp ne i64 %v62, 0
  %v64 = and i1 %v41, %v55
  br i1 %v64, label %v65, label %v66
v65:
  call void %add(ptr %v31, ptr %v18, ptr %v25)
  br label %v66
v66:
  %v67 = and i1 %v43, %v53
  br i1 %v67, label %v68, label %v69
v68:
  call void %sub(ptr %v31, ptr %v19, ptr %v24)
  br label %v69
v69:
  %v70 = and i1 %v41, %v57
  br i1 %v70, label %v71, label %v72
v71:
  call void %sub(ptr %v30, ptr %v18, ptr %v26)
  br label %v72
v72:
  %v73 = and i1 %v45, %v53
  br i1 %v73, label %v74, label %v75
v74:
  call void %add(ptr %v30, ptr %v20, ptr %v24)
  br label %v75
v75:
  %v76 = and i1 %v41, %v59
  br i1 %v76, label %v77, label %v78
v77:
  call void %add(ptr %v34, ptr %v18, ptr %v27)
  br label %v78
v78:
  %v79 = and i1 %v47, %v53
  br i1 %v79, label %v80, label %v81
v80:
  call void %sub(ptr %v34, ptr %v21, ptr %v24)
  br label %v81
v81:
  %v82 = and i1 %v41, %v61
  br i1 %v82, label %v83, label %v84
v83:
  call void %sub(ptr %v31, ptr %v18, ptr %v28)
  br label %v84
v84:
  %v85 = and i1 %v49, %v53
  br i1 %v85, label %v86, label %v87
v86:
  call void %add(ptr %v31, ptr %v22, ptr %v24)
  br label %v87
v87:
  %v88 = and i1 %v41, %v63
  br i1 %v88, label %v89, label %v90
v89:
  call void %sub(ptr %v32, ptr %v18, ptr %v29)
  br label %v90
v90:
  %v91 = and i1 %v51, %v53
  br i1 %v91, label %v92, label %v93
v92:
  call void %add(ptr %v32, ptr %v23, ptr %v24)
  br label %v93
v93:
  %v94 = and i1 %v41, %v63
  br i1 %v94, label %v95, label %v96
v95:
  call void %sub(ptr %v36, ptr %v18, ptr %v29)
  br label %v96
v96:
  %v97 = and i1 %v51, %v53
  br i1 %v97, label %v98, label %v99
v98:
  call void %add(ptr %v36, ptr %v23, ptr %v24)
  br label %v99
v99:
  %v100 = and i1 %v43, %v57
  br i1 %v100, label %v101, label %v102
v101:
  call void %sub(ptr %v33, ptr %v19, ptr %v26)
  br label %v102
v102:
  %v103 = and i1 %v45, %v55
  br i1 %v103, label %v104, label %v105
v104:
  call void %add(ptr %v33, ptr %v20, ptr %v25)
  br label %v105
v105:
  %v106 = and i1 %v43, %v59
  br i1 %v106, label %v107, label %v108
v107:
  call void %add(ptr %v35, ptr %v19, ptr %v27)
  br label %v108
v108:
  %v109 = and i1 %v47, %v55
  br i1 %v109, label %v110, label %v111
v110:
  call void %sub(ptr %v35, ptr %v21, ptr %v25)
  br label %v111
v111:
  %v112 = and i1 %v43, %v63
  br i1 %v112, label %v113, label %v114
v113:
  call void %sub(ptr %v38, ptr %v19, ptr %v29)
  br label %v114
v114:
  %v115 = and i1 %v51, %v55
  br i1 %v115, label %v116, label %v117
v116:
  call void %add(ptr %v38, ptr %v23, ptr %v25)
  br label %v117
v117:
  %v118 = and i1 %v45, %v59
  br i1 %v118, label %v119, label %v120
v119:
  call void %sub(ptr %v32, ptr %v20, ptr %v27)
  br label %v120
v120:
  %v121 = and i1 %v47, %v57
  br i1 %v121, label %v122, label %v123
v122:
  call void %add(ptr %v32, ptr %v21, ptr %v26)
  br label %v123
v123:
  %v124 = and i1 %v45, %v59
  br i1 %v124, label %v125, label %v126
v125:
  call void %add(ptr %v36, ptr %v20, ptr %v27)
  br label %v126
v126:
  %v127 = and i1 %v47, %v57
  br i1 %v127, label %v128, label %v129
v128:
  call void %sub(ptr %v36, ptr %v21, ptr %v26)
  br label %v129
v129:
  %v130 = and i1 %v45, %v61
  br i1 %v130, label %v131, label %v132
v131:
  call void %sub(ptr %v33, ptr %v20, ptr %v28)
  br label %v132
v132:
  %v133 = and i1 %v49, %v57
  br i1 %v133, label %v134, label %v135
v134:
  call void %add(ptr %v33, ptr %v22, ptr %v26)
  br label %v135
v135:
  %v136 = and i1 %v45, %v63
  br i1 %v136, label %v137, label %v138
v137:
  call void %sub(ptr %v39, ptr %v20, ptr %v29)
  br label %v138
v138:
  %v139 = and i1 %v51, %v57
  br i1 %v139, label %v140, label %v141
v140:
  call void %add(ptr %v39, ptr %v23, ptr %v26)
  br label %v141
v141:
  %v142 = and i1 %v47, %v61
  br i1 %v142, label %v143, label %v144
v143:
  call void %add(ptr %v35, ptr %v21, ptr %v28)
  br label %v144
v144:
  %v145 = and i1 %v49, %v59
  br i1 %v145, label %v146, label %v147
v146:
  call void %sub(ptr %v35, ptr %v22, ptr %v27)
  br label %v147
v147:
  %v148 = and i1 %v47, %v63
  br i1 %v148, label %v149, label %v150
v149:
  call void %add(ptr %v37, ptr %v21, ptr %v29)
  br label %v150
v150:
  %v151 = and i1 %v51, %v59
  br i1 %v151, label %v152, label %v153
v152:
  call void %sub(ptr %v37, ptr %v23, ptr %v27)
  br label %v153
v153:
  %v154 = and i1 %v49, %v63
  br i1 %v154, label %v155, label %v156
v155:
  call void %add(ptr %v38, ptr %v22, ptr %v29)
  br label %v156
v156:
  %v157 = and i1 %v51, %v61
  br i1 %v157, label %v158, label %v159
v158:
  call void %sub(ptr %v38, ptr %v23, ptr %v28)
  br label %v159
v159:
  %v160 = add i64 %v4, 1
  br label %v1
v3:
  ret void
}

define dllexport void @atom2(i64 %n, ptr %xx, ptr %yy, ptr %zz, ptr %ix, ptr %iy, ptr %iz, ptr %add, ptr %sub) {
entry:
  br label %v1
v1:
  %v4 = phi i64 [ 0, %entry ], [ %v183, %v182 ]
  %v5 = icmp ult i64 %v4, %n
  br i1 %v5, label %v2, label %v3
v2:
  %v6 = getelementptr i64, ptr %ix, i64 %v4
  %v7 = load i64, ptr %v6, align 8
  %v8 = mul i64 %v7, 6
  %v9 = getelementptr i64, ptr %xx, i64 %v8
  %v10 = getelementptr i64, ptr %iy, i64 %v4
  %v11 = load i64, ptr %v10, align 8
  %v12 = mul i64 %v11, 6
  %v13 = getelementptr i64, ptr %yy, i64 %v12
  %v14 = getelementptr i64, ptr %iz, i64 %v4
  %v15 = load i64, ptr %v14, align 8
  %v16 = mul i64 %v15, 21
  %v17 = getelementptr i64, ptr %zz, i64 %v16
  %v18 = getelementptr i64, ptr %v9, i64 0
  %v19 = getelementptr i64, ptr %v9, i64 1
  %v20 = getelementptr i64, ptr %v9, i64 2
  %v21 = getelementptr i64, ptr %v9, i64 3
  %v22 = getelementptr i64, ptr %v9, i64 4
  %v23 = getelementptr i64, ptr %v9, i64 5
  %v24 = getelementptr i64, ptr %v13, i64 0
  %v25 = getelementptr i64, ptr %v13, i64 1
  %v26 = getelementptr i64, ptr %v13, i64 2
  %v27 = getelementptr i64, ptr %v13, i64 3
  %v28 = getelementptr i64, ptr %v13, i64 4
  %v29 = getelementptr i64, ptr %v13, i64 5
  %v30 = getelementptr i64, ptr %v17, i64 0
  %v31 = getelementptr i64, ptr %v17, i64 1
  %v32 = getelementptr i64, ptr %v17, i64 2
  %v33 = getelementptr i64, ptr %v17, i64 3
  %v34 = getelementptr i64, ptr %v17, i64 4
  %v35 = getelementptr i64, ptr %v17, i64 5
  %v36 = getelementptr i64, ptr %v17, i64 6
  %v37 = getelementptr i64, ptr %v17, i64 7
  %v38 = getelementptr i64, ptr %v17, i64 8
  %v39 = getelementptr i64, ptr %v17, i64 9
  %v40 = getelementptr i64, ptr %v17, i64 10
  %v41 = getelementptr i64, ptr %v17, i64 11
  %v42 = getelementptr i64, ptr %v17, i64 12
  %v43 = getelementptr i64, ptr %v17, i64 13
  %v44 = getelementptr i64, ptr %v17, i64 14
  %v45 = getelementptr i64, ptr %v17, i64 15
  %v46 = getelementptr i64, ptr %v17, i64 16
  %v47 = getelementptr i64, ptr %v17, i64 17
  %v48 = getelementptr i64, ptr %v17, i64 18
  %v49 = getelementptr i64, ptr %v17, i64 19
  %v50 = getelementptr i64, ptr %v17, i64 20
  %v51 = load i64, ptr %v18, align 8
  %v52 = icmp ne i64 %v51, 0
  %v53 = load i64, ptr %v19, align 8
  %v54 = icmp ne i64 %v53, 0
  %v55 = load i64, ptr %v20, align 8
  %v56 = icmp ne i64 %v55, 0
  %v57 = load i64, ptr %v21, align 8
  %v58 = icmp ne i64 %v57, 0
  %v59 = load i64, ptr %v22, align 8
  %v60 = icmp ne i64 %v59, 0
  %v61 = load i64, ptr %v23, align 8
  %v62 = icmp ne i64 %v61, 0
  %v63 = load i64, ptr %v24, align 8
  %v64 = icmp ne i64 %v63, 0
  %v65 = load i64, ptr %v25, align 8
  %v66 = icmp ne i64 %v65, 0
  %v67 = load i64, ptr %v26, align 8
  %v68 = icmp ne i64 %v67, 0
  %v69 = load i64, ptr %v27, align 8
  %v70 = icmp ne i64 %v69, 0
  %v71 = load i64, ptr %v28, align 8
  %v72 = icmp ne i64 %v71, 0
  %v73 = load i64, ptr %v29, align 8
  %v74 = icmp ne i64 %v73, 0
  %v75 = and i1 %v52, %v64
  br i1 %v75, label %v76, label %v77
v76:
  call void %add(ptr %v30, ptr %v18, ptr %v24)
  br label %v77
v77:
  %v78 = and i1 %v52, %v66
  br i1 %v78, label %v79, label %v80
v79:
  call void %add(ptr %v31, ptr %v18, ptr %v25)
  br label %v80
v80:
  %v81 = and i1 %v54, %v64
  br i1 %v81, label %v82, label %v83
v82:
  call void %add(ptr %v31, ptr %v19, ptr %v24)
  br label %v83
v83:
  %v84 = and i1 %v52, %v68
  br i1 %v84, label %v85, label %v86
v85:
  call void %add(ptr %v32, ptr %v18, ptr %v26)
  br label %v86
v86:
  %v87 = and i1 %v56, %v64
  br i1 %v87, label %v88, label %v89
v88:
  call void %add(ptr %v32, ptr %v20, ptr %v24)
  br label %v89
v89:
  %v90 = and i1 %v52, %v70
  br i1 %v90, label %v91, label %v92
v91:
  call void %add(ptr %v33, ptr %v18, ptr %v27)
  br label %v92
v92:
  %v93 = and i1 %v58, %v64
  br i1 %v93, label %v94, label %v95
v94:
  call void %add(ptr %v33, ptr %v21, ptr %v24)
  br label %v95
v95:
  %v96 = and i1 %v52, %v72
  br i1 %v96, label %v97, label %v98
v97:
  call void %add(ptr %v34, ptr %v18, ptr %v28)
  br label %v98
v98:
  %v99 = and i1 %v60, %v64
  br i1 %v99, label %v100, label %v101
v100:
  call void %add(ptr %v34, ptr %v22, ptr %v24)
  br label %v101
v101:
  %v102 = and i1 %v52, %v74
  br i1 %v102, label %v103, label %v104
v103:
  call void %add(ptr %v35, ptr %v18, ptr %v29)
  br label %v104
v104:
  %v105 = and i1 %v62, %v64
  br i1 %v105, label %v106, label %v107
v106:
  call void %add(ptr %v35, ptr %v23, ptr %v24)
  br label %v107
v107:
  %v108 = and i1 %v54, %v66
  br i1 %v108, label %v109, label %v110
v109:
  call void %add(ptr %v36, ptr %v19, ptr %v25)
  br label %v110
v110:
  %v111 = and i1 %v54, %v68
  br i1 %v111, label %v112, label %v113
v112:
  call void %add(ptr %v37, ptr %v19, ptr %v26)
  br label %v113
v113:
  %v114 = and i1 %v56, %v66
  br i1 %v114, label %v115, label %v116
v115:
  call void %add(ptr %v37, ptr %v20, ptr %v25)
  br label %v116
v116:
  %v117 = and i1 %v54, %v70
  br i1 %v117, label %v118, label %v119
v118:
  call void %add(ptr %v38, ptr %v19, ptr %v27)
  br label %v119
v119:
  %v120 = and i1 %v58, %v66
  br i1 %v120, label %v121, label %v122
v121:
  call void %add(ptr %v38, ptr %v21, ptr %v25)
  br label %v122
v122:
  %v123 = and i1 %v54, %v72
  br i1 %v123, label %v124, label %v125
v124:
  call void %add(ptr %v39, ptr %v19, ptr %v28)
  br label %v125
v125:
  %v126 = and i1 %v60, %v66
  br i1 %v126, label %v127, label %v128
v127:
  call void %add(ptr %v39, ptr %v22, ptr %v25)
  br label %v128
v128:
  %v129 = and i1 %v54, %v74
  br i1 %v129, label %v130, label %v131
v130:
  call void %add(ptr %v40, ptr %v19, ptr %v29)
  br label %v131
v131:
  %v132 = and i1 %v62, %v66
  br i1 %v132, label %v133, label %v134
v133:
  call void %add(ptr %v40, ptr %v23, ptr %v25)
  br label %v134
v134:
  %v135 = and i1 %v56, %v68
  br i1 %v135, label %v136, label %v137
v136:
  call void %add(ptr %v41, ptr %v20, ptr %v26)
  br label %v137
v137:
  %v138 = and i1 %v56, %v70
  br i1 %v138, label %v139, label %v140
v139:
  call void %add(ptr %v42, ptr %v20, ptr %v27)
  br label %v140
v140:
  %v141 = and i1 %v58, %v68
  br i1 %v141, label %v142, label %v143
v142:
  call void %add(ptr %v42, ptr %v21, ptr %v26)
  br label %v143
v143:
  %v144 = and i1 %v56, %v72
  br i1 %v144, label %v145, label %v146
v145:
  call void %add(ptr %v43, ptr %v20, ptr %v28)
  br label %v146
v146:
  %v147 = and i1 %v60, %v68
  br i1 %v147, label %v148, label %v149
v148:
  call void %add(ptr %v43, ptr %v22, ptr %v26)
  br label %v149
v149:
  %v150 = and i1 %v56, %v74
  br i1 %v150, label %v151, label %v152
v151:
  call void %add(ptr %v44, ptr %v20, ptr %v29)
  br label %v152
v152:
  %v153 = and i1 %v62, %v68
  br i1 %v153, label %v154, label %v155
v154:
  call void %add(ptr %v44, ptr %v23, ptr %v26)
  br label %v155
v155:
  %v156 = and i1 %v58, %v70
  br i1 %v156, label %v157, label %v158
v157:
  call void %add(ptr %v45, ptr %v21, ptr %v27)
  br label %v158
v158:
  %v159 = and i1 %v58, %v72
  br i1 %v159, label %v160, label %v161
v160:
  call void %add(ptr %v46, ptr %v21, ptr %v28)
  br label %v161
v161:
  %v162 = and i1 %v60, %v70
  br i1 %v162, label %v163, label %v164
v163:
  call void %add(ptr %v46, ptr %v22, ptr %v27)
  br label %v164
v164:
  %v165 = and i1 %v58, %v74
  br i1 %v165, label %v166, label %v167
v166:
  call void %add(ptr %v47, ptr %v21, ptr %v29)
  br label %v167
v167:
  %v168 = and i1 %v62, %v70
  br i1 %v168, label %v169, label %v170
v169:
  call void %add(ptr %v47, ptr %v23, ptr %v27)
  br label %v170
v170:
  %v171 = and i1 %v60, %v72
  br i1 %v171, label %v172, label %v173
v172:
  call void %add(ptr %v48, ptr %v22, ptr %v28)
  br label %v173
v173:
  %v174 = and i1 %v60, %v74
  br i1 %v174, label %v175, label %v176
v175:
  call void %add(ptr %v49, ptr %v22, ptr %v29)
  br label %v176
v176:
  %v177 = and i1 %v62, %v72
  br i1 %v177, label %v178, label %v179
v178:
  call void %add(ptr %v49, ptr %v23, ptr %v28)
  br label %v179
v179:
  %v180 = and i1 %v62, %v74
  br i1 %v180, label %v181, label %v182
v181:
  call void %add(ptr %v50, ptr %v23, ptr %v29)
  br label %v182
v182:
  %v183 = add i64 %v4, 1
  br label %v1
v3:
  ret void
}

define dllexport void @matadd(i64 %n, i64 %dim, ptr %xx, ptr %ff, ptr %zz, ptr %ix, ptr %iz, ptr %add) {
entry:
  br label %v1
v1:
  %v4 = phi i64 [ 0, %entry ], [ %v39, %v16 ]
  %v5 = icmp ult i64 %v4, %n
  br i1 %v5, label %v2, label %v3
v2:
  %v6 = getelementptr i64, ptr %ix, i64 %v4
  %v7 = load i64, ptr %v6, align 8
  %v8 = mul i64 %v7, %dim
  %v9 = getelementptr i64, ptr %xx, i64 %v8
  %v10 = getelementptr i64, ptr %iz, i64 %v4
  %v11 = load i64, ptr %v10, align 8
  %v12 = mul i64 %v11, %dim
  %v13 = getelementptr i64, ptr %zz, i64 %v12
  br label %v14
v14:
  %v17 = phi i64 [ 0, %v2 ], [ %v38, %v25 ]
  %v18 = icmp ult i64 %v17, %dim
  br i1 %v18, label %v15, label %v16
v15:
  %v19 = getelementptr i64, ptr %v9, i64 %v17
  %v20 = mul i64 %v17, %dim
  %v21 = getelementptr i64, ptr %ff, i64 %v20
  %v22 = load i64, ptr %v19, align 8
  %v23 = icmp ne i64 %v22, 0
  br i1 %v23, label %v24, label %v25
v24:
  br label %v26
v26:
  %v29 = phi i64 [ 0, %v24 ], [ %v37, %v35 ]
  %v30 = icmp ult i64 %v29, %dim
  br i1 %v30, label %v27, label %v28
v27:
  %v31 = getelementptr i64, ptr %v21, i64 %v29
  %v32 = load i64, ptr %v31, align 8
  %v33 = icmp ne i64 %v32, 0
  br i1 %v33, label %v34, label %v35
v34:
  %v36 = getelementptr i64, ptr %v13, i64 %v29
  call void %add(ptr %v36, ptr %v19, ptr %v31)
  br label %v35
v35:
  %v37 = add i64 %v29, 1
  br label %v26
v28:
  br label %v25
v25:
  %v38 = add i64 %v17, 1
  br label %v14
v16:
  %v39 = add i64 %v4, 1
  br label %v1
v3:
  ret void
}

define dllexport void @edgeadd(i64 %n, i64 %dim, ptr %xx, ptr %yy, ptr %mm, ptr %zz, ptr %ix, ptr %iy, ptr %im, ptr %iz, ptr %tmp, ptr %add, ptr %zero) {
entry:
  br label %v1
v1:
  %v4 = phi i64 [ 0, %entry ], [ %v39, %v38 ]
  %v5 = icmp ult i64 %v4, %n
  br i1 %v5, label %v2, label %v3
v2:
  %v6 = getelementptr i64, ptr %ix, i64 %v4
  %v7 = load i64, ptr %v6, align 8
  %v8 = mul i64 %v7, %dim
  %v9 = getelementptr i64, ptr %xx, i64 %v8
  %v10 = getelementptr i64, ptr %iy, i64 %v4
  %v11 = load i64, ptr %v10, align 8
  %v12 = mul i64 %v11, %dim
  %v13 = getelementptr i64, ptr %yy, i64 %v12
  %v14 = getelementptr i64, ptr %im, i64 %v4
  %v15 = load i64, ptr %v14, align 8
  %v16 = getelementptr i64, ptr %mm, i64 %v15
  %v17 = getelementptr i64, ptr %iz, i64 %v4
  %v18 = load i64, ptr %v17, align 8
  %v19 = getelementptr i64, ptr %zz, i64 %v18
  call void %zero(ptr %tmp)
  br label %v20
v20:
  %v23 = phi i64 [ 0, %v2 ], [ %v34, %v33 ]
  %v24 = icmp ult i64 %v23, %dim
  br i1 %v24, label %v21, label %v22
v21:
  %v25 = getelementptr i64, ptr %v9, i64 %v23
  %v26 = getelementptr i64, ptr %v13, i64 %v23
  %v27 = load i64, ptr %v25, align 8
  %v28 = icmp ne i64 %v27, 0
  %v29 = load i64, ptr %v26, align 8
  %v30 = icmp ne i64 %v29, 0
  %v31 = and i1 %v28, %v30
  br i1 %v31, label %v32, label %v33
v32:
  call void %add(ptr %tmp, ptr %v25, ptr %v26)
  br label %v33
v33:
  %v34 = add i64 %v23, 1
  br label %v20
v22:
  %v35 = load i64, ptr %tmp, align 8
  %v36 = icmp ne i64 %v35, 0
  br i1 %v36, label %v37, label %v38
v37:
  call void %add(ptr %v19, ptr %tmp, ptr %v16)
  br label %v38
v38:
  %v39 = add i64 %v4, 1
  br label %v1
v3:
  ret void
}
