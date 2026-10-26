#!/bin/bash

list_file="$1"

if [[ -z "$list_file" ]]; then
  echo "Usage: $0 list_file"
  echo "Convert a list of elements in text file to a R vector"
  exit 1
fi

n=$(wc -l < "$list_file")

printf "c("
while read -r elem; do
  printf "\"$elem\""
  n=$((n-1))
  if ((n > 0)); then
    printf ","
  fi
done < "$list_file"
printf ")\n"

