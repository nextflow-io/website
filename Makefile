publish:
	aws s3 sync output/ s3://www2.nextflow.io \
	 --cache-control max-age=2592000 \
	 --metadata-directive REPLACE \
	 --storage-class STANDARD \
	 --acl public-read \
	 --exclude "$0" \
	 --exclude stats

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
	 --exclude "$0"

invalidate:
	aws cloudfront create-invalidation --distribution-id E3RPV5P71OW0UF --paths '/*'

build:
	npm install
	npm run build

dev:
	npm install
	npm run dev
