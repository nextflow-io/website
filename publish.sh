#!/bin/bash

export AWS_ACCESS_KEY_ID=$NXF_AWS_ACCESS
export AWS_SECRET_ACCESS_KEY=$NXF_AWS_SECRET
 
aws s3 sync output/ s3://www2.nextflow.io \
 --cache-control max-age=2592000 \
 --metadata-directive REPLACE \
 --storage-class STANDARD \
 --acl public-read \
 --exclude "$0" \
 --exclude stats \
 "$@"

# /stats has no extension, so upload it on its own with an HTML content type
aws s3 cp output/stats s3://www2.nextflow.io/stats \
 --content-type "text/html; charset=utf-8" \
 --cache-control max-age=2592000 \
 --storage-class STANDARD \
 --acl public-read

aws s3 sync --delete output/docs s3://www2.nextflow.io/docs \
 --cache-control max-age=2592000 \
 --metadata-directive REPLACE \
 --storage-class STANDARD \
 --acl public-read \
 --exclude "$0" \
 "$@"