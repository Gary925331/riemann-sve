FROM alpine:3.20
RUN apk add --no-cache libgomp
RUN apk add --no-cache build-base
WORKDIR /usr/src/app
COPY makefile *.c *.h ./
RUN make
ENTRYPOINT ["/usr/src/app/main"]
CMD ["4", "0", "1"]
