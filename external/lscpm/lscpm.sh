#!/bin/bash

linkstream=$1
k=$2

(python3 LS_kCliques.py $linkstream $((k-1)); echo "X" ; python3 LS_kCliques.py $linkstream $k) | python3 LS_CPM.py $k
